/**
 * @file linear_static_topo.cpp
 * @brief Implements topology-aware linear static analysis.
 *
 * Topology density and orientation settings affect structural stiffness and
 * sensitivity recovery. Current ModelData conditions supply loads and prescribed
 * components using the same assembly path as LinearStatic. Temporary scaling
 * fields belong to this numerical solve; direct history and named definitions
 * remain model-owned. Constraint reduction and sparse solution reuse existing
 * structural analysis utilities.
 *
 * @see LinearStaticTopo
 * @see LinearStatic
 */

#include "linear_static_topo.h"

#include "../constraints/transformer/constraint_transformer.h"
#include "../constraints/types/equation.h"
#include "../constraints/types/rbm.h"
#include "../core/logging.h"
#include "../mattools/assemble.h"
#include "../mattools/all_finite.h"
#include "../mattools/mask_field.h"
#include "../solve/eigval/solve_eigval.h"
#include "tools/constraint_builder.h"
#include "tools/inertia_relief.h"
#include "tools/rebalance_loads.h"

#include <cmath>
#include <limits>

using fem::constraint::ConstraintTransformer;

namespace fem { namespace loadcase {

/**
 * @brief Validates the topology fields, free-body settings and solver combination.
 *
 * Inertia relief and load rebalancing require that no structural support is
 * active. Lagrange constraints cannot be combined with an indirect solver.
 */
void LinearStaticTopo::validate() const {
    logging::error(density != nullptr,
        "LinearStaticTopo: density field not initialized");

    // Free-body load balancing requires the complete active support state to be empty
    const bool supports_active =
        !target_conditions.get(bc::SUPPORT).empty();

    if (inertia_relief) {
        logging::error(!supports_active,
            "InertiaRelief: requires no active structural supports. "
            "Clear direct SUPPORT history and remove active support collector definitions.");

        logging::error(model->_data->elem_sets.has("EALL")
                    && model->_data->elem_sets.get("EALL") != nullptr,
            "InertiaRelief: EALL element set is not available");
    }

    if (rebalance_loads) {
        logging::error(!supports_active,
            "Rebalancing Loads: requires no active structural supports. "
            "Clear direct SUPPORT history and deselect non-empty support collectors.");
    }

    if (constraint_method == ConstraintTransformer::Method::Lagrange && method == solver::INDIRECT) {
        logging::error(false,
            "Invalid solver/constraint combination\n"
            "Constraint | Backend   | DIRECT       | INDIRECT\n"
            "NULLSPACE  | CPU MKL   | Yes          | Yes\n"
            "NULLSPACE  | CPU Eigen | Yes          | Yes\n"
            "NULLSPACE  | GPU       | Yes          | Yes\n"
            "NULLSPACE  | GPU cuDSS | Yes          | Yes\n"
            "LAGRANGE   | CPU MKL   | Yes          | No\n"
            "LAGRANGE   | CPU Eigen | Limited      | No\n"
            "LAGRANGE   | GPU       | No           | No\n"
            "LAGRANGE   | GPU cuDSS | Yes          | No\n"
            "ELIMINATION| CPU MKL   | Yes          | Yes\n"
            "ELIMINATION| CPU Eigen | Yes          | Yes\n"
            "ELIMINATION| GPU       | Yes          | Yes\n"
            "ELIMINATION| GPU cuDSS | Yes          | Yes");
    }
}

/**
 * @brief Binds the penalized stiffness scale and material orientation.
 *
 * Each element stiffness is scaled by rho^p (SIMP). Elements with a nonfinite
 * density keep the default scale. Both fields must be bound before the element
 * caches are initialized and are released again in finish().
 */
void LinearStaticTopo::prepare() {
    print_banner("LINEAR STATIC TOPO");

    // Penalized element stiffness scale rho^p
    model::Field::Ptr stiffness = model->_data->create_field("TOPO_DENSITY_STIFFNESS", model::FieldDomain::ELEMENT, 1, false, false);

    for (Index i = 0; i < stiffness->rows; ++i) {
        if (!std::isnan((*density)(i)) && std::isfinite((*density)(i))) {
            (*stiffness)(i) = std::pow((*density)(i), exponent);
        }
    }

    // Bind the topology fields for element evaluation
    model->_data->element_stiffness_scale = stiffness;
    model->_data->material_orientation    = orientation;
}

/**
 * @brief Releases the topology fields bound in prepare().
 *
 * Runs also when the analysis fails, so later steps never see a stale
 * stiffness scale or orientation.
 */
void LinearStaticTopo::finish() noexcept {
    model->_data->element_stiffness_scale = nullptr;
    model->_data->material_orientation    = nullptr;
}

/**
 * Executes density/orientation-dependent equilibrium for current model conditions.
 *
 * Topology parameters establish element stiffness scaling and material bases.
 * Current direct conditions and collector-activated conditions supply the structural RHS
 * and prescribed components. Free-body balancing validates actual support state
 * and may temporarily add an RBM for inertia relief during constraint collection.
 *
 * The reduced linear solve uses the scaled stiffness operator. Global recovery
 * supplies displacement, stress, strain and topology sensitivities for requested
 * output. Temporary model field handles and element caches are restored after
 * writing; persistent condition history remains owned by ModelData.
 */
void LinearStaticTopo::execute() {
    // Enumerate the current structural system in global generalized coordinates
    auto system_dofs = Timer::measure(
        [&]() { return model->build_structural_dofs(); },
        "numbering structural degrees of freedom"
    );

    // Assemble direct history and collector-activated conditions from the current model
    auto global_load_mat = Timer::measure(
        [&]() { return build_step_load_matrix(step_period, Precision(1), model::SystemDofs{}, nullptr); },
        "constructing load matrix (node x 6)"
    );

    if (inertia_relief) {
        Timer::measure(
            [&]() {
                fem::apply_inertia_relief(
                    *model->_data,
                    global_load_mat,
                    inertia_relief_consider_point_masses
                );

                // This RBM is analysis-local bookkeeping, not a Model factory
                // concern. It is stored directly and removed after collection.
                model->_data->rbms.emplace_back(model->_data->elem_sets.get("EALL"));
            },
            "InertiaRelief: adjusting external load matrix and adding RBM"
        );
    }

    if (rebalance_loads) {
        Timer::measure(
            [&]() { fem::rebalance_loads(*model->_data, global_load_mat); },
            "rebalancing of loads"
        );
    }

    auto groups = Timer::measure(
        [&]() { return model->collect_constraints(system_dofs, target_conditions); },
        "building constraints"
    );
    report_constraint_groups(groups);
    tools::ConstraintBuilder constraints(system_dofs, groups.flatten());

    auto K = Timer::measure(
        [&]() { return model->build_stiffness_matrix(system_dofs); },
        "constructing stiffness matrix K(rho^p, theta)"
    );

    model::Field reference_displacement = model->_data->create_field_("REFERENCE_DISPLACEMENT", model::FieldDomain::NODE, 6, false);
    reference_displacement.set_zero();

    model::Field reference_internal = model->_data->create_field_("REFERENCE_INTERNAL_FORCES", model::FieldDomain::ELEMENT_NODAL, 6, false);
    model->build_internal_force(
        reference_internal,
        reference_displacement,
        model->_data->temperature.get(),
        nullptr,
        nullptr,
        false);

    auto f_external = Timer::measure(
        [&]() { return system_dofs.reduce(global_load_mat); },
        "reducing load matrix -> active external vector"
    );
    auto f_reference = Timer::measure(
        [&]() { return system_dofs.reduce(reference_internal.nodal_sum(*model->_data)); },
        "reducing reference internal force -> active vector"
    );
    auto f = f_external - f_reference;

    const auto direct_matrix_type =
        constraint_method == ConstraintTransformer::Method::Lagrange
            ? solver::DirectSolverMatrixType::General
            : solver::DirectSolverMatrixType::SPD;

    auto CT = constraints.build(K.rows(), constraint_method);

    if (inertia_relief) {
        logging::error(!model->_data->rbms.empty(),
            "InertiaRelief: expected a temporary RBM to be present, but rbms is empty");
        model->_data->rbms.pop_back();
    }

    auto A = Timer::measure(
        [&]() { return CT->assemble_system_matrix(K); },
        "assembling constraint system matrix"
    );
    auto b = Timer::measure(
        [&]() { return CT->assemble_system_rhs(K, f); },
        "assembling constraint system RHS"
    );

    // Reject nonfinite system coefficients before passing them to the solver.
    logging::error(mattools::all_finite(A),
        "Matrix A contains NaN/Inf entries");
    logging::error(b.allFinite(),
        "b contains NaN/Inf entries");

    auto q = Timer::measure(
        [&]() { return solve(device, method, A, b, direct_matrix_type); },
        "solving reduced system A q = b"
    );

    auto u = Timer::measure(
        [&]() { return CT->recover_displacement(q); },
        "recovering full displacement vector u"
    );
    auto r_support = Timer::measure(
        [&]() { return CT->support_reactions(K, f, q); },
        "computing support reactions via multipliers (C_supp^T lambda)"
    );

    auto global_disp_mat = Timer::measure(
        [&]() { return system_dofs.expand(u); },
        "expanding displacement vector to matrix form"
    );
    auto global_react_mat = Timer::measure(
        [&]() { return system_dofs.expand(r_support); },
        "expanding support reactions to matrix form"
    );

    // Compliance is also required to form the topology density sensitivity,
    // so compute it once here and expose it as an already available field.
    // Other ordinary FE results remain lazy output-handler recoveries.
    auto compliance_raw = model->compute_compliance(global_disp_mat);
    model::Field density_grad = model->_data->create_field_(
        "DENS_GRAD", model::FieldDomain::ELEMENT, 1, false);

    const Index element_count = static_cast<Index>(model->_data->elements.size());
    for (Index r = 0; r < element_count; ++r) {
        const Precision rho  = (*density)(r, 0);
        density_grad(r, 0) = -exponent * compliance_raw(r, 0) / rho;
    }

    const bool has_orientation = orientation != nullptr;

    BooleanMatrix support_mask(system_dofs.nodes(), system_dofs.width());
    support_mask.setConstant(false);
    for (const auto& eq : groups.supports) {
        for (const auto& e : eq.entries) {
            if (e.node_id >= 0 && e.node_id < support_mask.rows()
             && e.dof < support_mask.cols()
             && system_dofs(e.node_id, e.dof) != -1) {
                support_mask(e.node_id, e.dof) = true;
            }
        }
    }

    auto reaction_masked = mattools::mask_field(
        global_react_mat,
        support_mask,
        "REACTION_FORCES"
    );

    using io::writer::OutputField;

    // Default topology output also includes orientation data when available
    if (output.empty()) {
        output.request({
            {OutputField::DISPLACEMENT        , model::FieldDomain::NODE},
            {OutputField::STRAIN              , model::FieldDomain::NODE},
            {OutputField::STRESS              , model::FieldDomain::NODE},
            {OutputField::EXTERNAL_FORCES     , model::FieldDomain::NODE},
            {OutputField::REACTION_FORCES     , model::FieldDomain::NODE},
            {OutputField::COMPLIANCE          , model::FieldDomain::ELEMENT},
            {OutputField::DENS_GRAD           , model::FieldDomain::ELEMENT},
            {OutputField::VOLUME              , model::FieldDomain::ELEMENT},
            {OutputField::DENSITY             , model::FieldDomain::ELEMENT},
            {OutputField::SHEAR_FLOW          , model::FieldDomain::ELEMENT_NODAL}
        });
        if (has_orientation) {
            output.request({
                {OutputField::ORIENTATION_GRAD, model::FieldDomain::ELEMENT},
                {OutputField::ORIENTATION,      model::FieldDomain::ELEMENT}
            });
        }
    }

    writer->add_loadcase(id, io::writer::WriterStepType::Static);

    output.begin_frame();
    output.provide(OutputField::DISPLACEMENT,        global_disp_mat);
    output.provide(OutputField::EXTERNAL_FORCES,     global_load_mat);
    output.provide(OutputField::REACTION_FORCES,     reaction_masked);
    output.provide(OutputField::COMPLIANCE,          compliance_raw);
    output.provide(OutputField::DENS_GRAD,           density_grad);
    output.provide(OutputField::DENSITY,             *density);
    if (has_orientation) output.provide(OutputField::ORIENTATION, *orientation);

    output.write_frame(*writer, model->_data.get());

    CT->post_check_static(K, f, q);

    // The final topology-static equilibrium is a physical static state.
    model->set_displacement(global_disp_mat);
}

}} // namespace fem::loadcase
