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
#include "../core/config.h"

#include "../constraints/transformer/constraint_transformer.h"
#include "../constraints/types/equation.h"
#include "../core/logging.h"
#include "../core/timer.h"
#include "../io/writer/write_mtx.h"

#include <algorithm>
#include <cmath>
#include <iomanip>

namespace fem { namespace loadcase {

using fem::constraint::ConstraintTransformer;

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
void Transient::run() {
    // A loadcase-local INITIALVELOCITY overrides the persistent model initial
    // condition. Otherwise use ModelData::velocity as the model-state source.
    const auto velocity_state = initial_velocity ? initial_velocity : model->_data->velocity;
    if (velocity_state) {
        logging::error(velocity_state->domain == fem::model::FieldDomain::NODE,
            "Initial velocity field must be a node field");
        logging::error(velocity_state->components == 6,
            "Initial velocity field must have exactly 6 components");

    }

    if (global_config.datacheck_only) {
        return;
    }

    // Apply step-specific defaults only when no output variables were requested
    if (output.empty()) {
        using io::writer::OutputField;
        output.request({
            {OutputField::DISPLACEMENT, model::FieldDomain::NODE},
            {OutputField::VELOCITY    , model::FieldDomain::NODE},
            {OutputField::ACCELERATION, model::FieldDomain::NODE}
        });
    }

    // Banner
    logging::info(true, "");
    logging::info(true, "===============================================================================================");
    logging::info(true, "LINEAR TRANSIENT ANALYSIS (Implicit Newmark-β)");
    logging::info(true, "===============================================================================================");
    logging::info(true, "");

    // (0) Materials/sections
    model->assign_sections();
    model->step_begin();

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

    // (3) Active stiffness K and mass M
    auto K = Timer::measure(
        [&]() { return model->build_stiffness_matrix(system_dofs); },
        "constructing stiffness matrix K"
    );
    auto M = Timer::measure(
        [&]() { return model->build_lumped_mass_matrix(system_dofs); },
        "constructing mass matrix M"
    );

    // (4) Build constraint transformer (u = u_p + T q)
    auto CT = Timer::measure(
        [&]() {
            ConstraintTransformer::Options copt;
            return std::make_unique<ConstraintTransformer>(
                equations,
                system_dofs,
                K.rows(),            // n active DOFs
                copt
            );
        },
        "building constraint transformer"
    );

    // Diagnostics
    logging::info(true, "");
    logging::info(true, "Constraint summary");
    logging::up();
    logging::info(true, "m (rows of C)     : ", CT->report().equations);
    logging::info(true, "n (cols of C)     : ", CT->report().dofs);
    logging::info(true, "rank(C)           : ", CT->rank());
    logging::info(true, "solver unknowns   : ", CT->unknowns());
    logging::info(true, "homogeneous       : ", CT->homogeneous() ? "true" : "false");
    logging::down();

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

    // (8) Newmark options + IC (zeros in reduced space unless user provided an initial velocity field)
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

    if (velocity_state) {
        auto v_active = system_dofs.reduce(*velocity_state);
        // Map to reduced initial velocity qdot0 = T^T v_active
        qdot0 = CT->project_vector(v_active);
    }
    solver::NewmarkIC ic{q0, qdot0, DynamicVector()}; // a0 computed internally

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

        auto U_mat = system_dofs.expand(u_full);
        auto V_mat = system_dofs.expand(v_full);
        auto A_mat = system_dofs.expand(a_full);

        using io::writer::OutputField;
        output.begin_frame(frame_time, "_" + std::to_string(k));
        output.provide(OutputField::DISPLACEMENT,        U_mat);
        output.provide(OutputField::VELOCITY,            V_mat);
        output.provide(OutputField::ACCELERATION,        A_mat);
        output.write_frame(*writer, model->_data.get());
    }

    logging::info(true, "Transient analysis completed.");
    model->step_end();
}
}} // namespace fem::loadcase
