/**
 * @file linear_transient.cpp
 * @brief Linear transient analysis (implicit Newmark-β) using affine null-space map u = u_p + T q.
 *
 * The transient procedure reduces structural stiffness, mass and damping through
 * the affine constraint transformation and integrates reduced dynamics with
 * implicit Newmark stepping. Current ModelData conditions supply supports and
 * amplitude-dependent forces. Spatial load bases are derived numerical fields;
 * input-history definitions remain owned exclusively by the model.
 *
 * @see Transient
 * @see Model::build_load_basis
 * @see constraint::ConstraintTransformer
 */

#include "linear_transient.h"

#include "../constraints/transformer/constraint_transformer.h"
#include "../constraints/types/equation.h"
#include "../core/logging.h"
#include "../core/timer.h"
#include "../io/writer/write_mtx.h"
#include "tools/constraint_builder.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <utility>

namespace fem { namespace loadcase {

using fem::constraint::ConstraintTransformer;

/**
 * @brief Validates the initial velocity field of the transient analysis.
 *
 * A loadcase-local INITIALVELOCITY overrides the persistent model initial
 * condition. Whichever source is used must be a nodal field with six
 * components.
 */
void Transient::validate() const {
    // Resolve the initial velocity source and check its layout
    const model::Field* velocity_state = initial_velocity ? initial_velocity.get()
        : (state.velocity ? &state.velocity : model->_data->initial_velocity.get());
    if (velocity_state) {
        logging::error(velocity_state->domain == fem::model::FieldDomain::NODE,
            "Initial velocity field must be a node field");
        logging::error(velocity_state->components() == 6,
            "Initial velocity field must have exactly 6 components");
    }
}

/**
 * @brief Applies default outputs and logs the analysis banner.
 */
void Transient::prepare() {
    // Apply step-specific defaults only when no output variables were requested
    if (output.empty()) {
        using io::writer::OutputField;
        output.request({
            {OutputField::DISPLACEMENT, model::FieldDomain::NODE},
            {OutputField::VELOCITY    , model::FieldDomain::NODE},
            {OutputField::ACCELERATION, model::FieldDomain::NODE}
        });
    }

    print_banner("LINEAR TRANSIENT ANALYSIS (Implicit Newmark-β)");
}

/**
 * Integrates linear dynamics using the current model conditions and amplitudes.
 *
 * Current support history and collector-derived activations define the affine kinematic map;
 * only homogeneous prescriptions are supported by this time integration path.
 * Stiffness, mass and optional Rayleigh damping are reduced before implicit
 * Newmark stepping. Current loads are decomposed into nominal spatial fields
 * grouped by shared amplitude so time scaling avoids repeated geometric assembly.
 *
 * Initial displacement/velocity state is mapped to reduced coordinates. Solver
 * callbacks evaluate the external RHS at each time, expand converged frames and
 * write requested fields according to the configured cadence. Numerical bases
 * and response frames retain no condition definitions or condition activations.
 */
void Transient::execute() {
    // A loadcase-local INITIALVELOCITY overrides the persistent model initial
    // condition. Otherwise continue from the velocity of the accepted State.
    if (initial_velocity) state.velocity = *initial_velocity;

    // (1) Unconstrained DOF index
    auto system_dofs = Timer::measure(
        [&]() { return model->build_structural_dofs(); },
        "numbering structural degrees of freedom"
    );

    // (2) Constraint equations
    auto equations = Timer::measure(
        [&]() {
            auto groups = this->model->collect_constraints(system_dofs, target_conditions);
            return groups.flatten();
        },
        "building constraints"
    );

    // Linearize at zero displacement and stress-free temperature
    model::State reference = state.reference();
    output.set_base(&reference);

    // (3) Active stiffness K and mass M
    auto K = Timer::measure(
        [&]() { return model->build_stiffness_matrix(system_dofs, reference); },
        "constructing stiffness matrix K"
    );
    auto M = Timer::measure(
        [&]() { return model->build_lumped_mass_matrix(system_dofs); },
        "constructing mass matrix M"
    );

    // (4) Build constraint transformer (u = u_p + T q)
    tools::ConstraintBuilder constraints(system_dofs, std::move(equations));
    auto CT = constraints.build(K.rows(), ConstraintTransformer::Options{});

    // (5) Reduce operators to master space: A = Tᵀ K T, Mr = Tᵀ M T
    auto A = Timer::measure(
        [&]() { return CT->assemble_system_matrix(K); },
        "assembling reduced stiffness A = T^T K T"
    );
    auto Mr = Timer::measure(
        [&]() { return CT->assemble_system_matrix(M); },
        "assembling reduced mass Mr = T^T M T"
    );

    // (6) Rayleigh damping in reduced space: Cr = α Mr + β A
    SparseMatrix Cr(A.rows(), A.cols());
    if (rayleigh.has_value()) {
        Cr = rayleigh->build(Mr, A);
    } else {
        Cr.setZero();
    }

    // Optional: dump matrices
    if (!stiffness_file.empty()) {
        io::writer::write_mtx(stiffness_file + "_K.mtx", K , 0, 17);
        io::writer::write_mtx(stiffness_file + "_A.mtx", A , 0, 17);
    }
    if (!mass_file.empty()) {
        io::writer::write_mtx(mass_file + "_M.mtx", M  , 0, 17);
        io::writer::write_mtx(mass_file + "_Mr.mtx", Mr, 0, 17);
    }
    if (!damping_file.empty()) {
        io::writer::write_mtx(damping_file + "_C.mtx", Cr, 0, 17);
    }

    // (7) Build time-dependent reduced force callback for the solver
    auto reduced_force = [this,
                           &system_dofs,
                           CT_ptr = CT.get(),
                           &K](double time) -> DynamicVector {
        auto load_matrix = build_target_load_matrix(time);
        auto f_active = system_dofs.reduce(load_matrix);
        return CT_ptr->assemble_system_rhs(K, f_active);
    };

    solver::NewmarkForceBasis reduced_force_basis;
    if (device == solver::GPU) {
        auto load_basis = model->build_load_basis(target_conditions);
        reduced_force_basis.reserve(load_basis.size());
        for (auto& [amplitude, load_matrix] : load_basis) {
            auto f_active = system_dofs.reduce(load_matrix);
            reduced_force_basis.emplace_back(amplitude, CT->assemble_system_rhs(K, f_active));
        }
    }

    // (8) Newmark options + initial conditions from the accepted state
    solver::NewmarkOpts optsNm;
    optsNm.beta    = beta;
    optsNm.gamma   = gamma;
    optsNm.dt      = dt;
    optsNm.t_start = t_start;
    optsNm.t_end   = t_end;
    optsNm.device  = device;
    optsNm.method  = method;

    DynamicVector q0    = DynamicVector::Zero(A.rows());
    DynamicVector qdot0 = DynamicVector::Zero(A.rows());

    // A reduced coordinate is exactly its physical master DOF (minus the
    // affine particular displacement). T^T is a force projection, not the
    // inverse of the generally non-orthonormal displacement map.
    const auto& map = CT->reduced_map();
    if (state.displacement) {
        const DynamicVector u_active = system_dofs.reduce(state.displacement);
        for (Index i = 0; i < map.n_master(); ++i) {
            q0(i) = u_active(map.masters[i]) - map.particular(map.masters[i]);
        }
    }
    if (state.velocity) {
        const DynamicVector v_active = system_dofs.reduce(state.velocity);
        for (Index i = 0; i < map.n_master(); ++i) {
            qdot0(i) = v_active(map.masters[i]);
        }
    }
    // Recompute a0 from equilibrium: loads/constraints may change at a step boundary.
    solver::NewmarkIC ic{q0, qdot0, DynamicVector()};

    // (9) Solve reduced transient problem
    auto result = solver::newmark_linear(Mr, Cr, A, ic, optsNm, reduced_force, reduced_force_basis);

    // (10) Write results with cadence
    const Index n_steps = static_cast<Index>(std::ceil(std::max(0.0, t_end - t_start) / dt));
    Index write_stride = std::max<Index>(1, write_every_steps);
    if (write_every_time > 0.0) {
        write_stride = std::max<Index>(1, static_cast<Index>(std::round(write_every_time / dt)));
    }

    writer->add_loadcase(id, io::writer::WriterStepType::Dynamic);

    for (Index k = 0; k <= n_steps; ++k) {
        if (k % write_stride != 0 && k != n_steps) continue; // always write last
        const auto& qk  = result.u[k];
        const auto& qvk = result.v[k];
        const auto& qak = result.a[k];
        const Precision frame_time =
            static_cast<Precision>(t_start + static_cast<double>(k) * dt);

        // Newmark supplies displacement, velocity and acceleration directly.
        // Any additional requested quantity is resolved from these basis fields.
        auto u_full = CT->recover_displacement(qk);
        auto v_full = CT->recover_velocity(qvk);
        auto a_full = CT->recover_acceleration(qak);

        state.displacement = system_dofs.expand(u_full);
        state.velocity     = system_dofs.expand(v_full);
        state.acceleration = system_dofs.expand(a_full);

        using io::writer::OutputField;
        output.begin_frame(frame_time, "_" + std::to_string(k));
        output.provide(OutputField::DISPLACEMENT, state.displacement);
        output.provide(OutputField::VELOCITY,     state.velocity);
        output.provide(OutputField::ACCELERATION, state.acceleration);
        output.write_frame(*writer, model->_data.get());
    }

    // Synchronize legacy geometry consumers after the final committed frame.
    model->set_displacement(state.displacement);
    logging::info(true, "Transient analysis completed.");
}
}} // namespace fem::loadcase
