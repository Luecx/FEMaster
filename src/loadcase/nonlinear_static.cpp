/**
 * @file nonlinear_static.cpp
 * @brief Implements incremental nonlinear static analysis.
 *
 * The nonlinear static load case assembles reduced equilibrium equations for
 * updated nodal positions, applies linear constraints through a null-space
 * transformer, and solves the resulting nonlinear path with either direct load
 * control or arc-length control.
 *
 * Element and contact contributions are evaluated in the current configuration.
 * External loads and prescribed displacements enter through the affine
 * constraint recovery
 *
 *     u(lambda, q) = u_initial + lambda * u_particular + T q.
 *
 * The load case wires stateful nonlinear subsystems into the generic trial
 * callbacks owned by the path controllers. `NonlinearStateManager` owns the
 * material history buffers and coordinates contact trial state, while the
 * nonlinear solver remains independent of both state implementations.
 *
 * @see NonlinearStatic
 * @see tools::LoadControl
 * @see tools::ArcLengthControl
 * @see tools::NonlinearStateManager
 */

#include "nonlinear_static.h"

#include "../constraints/transformer/constraint_transformer.h"
#include "../core/logging.h"
#include "../core/nonlinear_debug.h"
#include "../core/timer.h"
#include "../mattools/mask_field.h"
#include "../model/model.h"
#include "../solve/get_solver_name.h"
#include "../io/writer/write_mtx.h"
#include "tools/arc_length_control.h"
#include "tools/load_control.h"
#include "tools/nonlinear_state_manager.h"
#include "tools/regularise_stiffness.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <memory>
#include <string>
#include <utility>

namespace fem {
namespace loadcase {

using constraint::ConstraintTransformer;

namespace {

model::Field current_positions_from_displacement(
    const model::Field& reference,
    const model::Field& displacement
) {
    logging::error(reference.domain == model::FieldDomain::NODE,
                   "NonlinearStatic: reference positions must use NODE domain");
    logging::error(displacement.domain == model::FieldDomain::NODE,
                   "NonlinearStatic: displacement must use NODE domain");
    logging::error(reference.rows == displacement.rows,
                   "NonlinearStatic: reference/displacement row mismatch");
    logging::error(reference.components == displacement.components,
                   "NonlinearStatic: reference/displacement component mismatch");
    logging::error(reference.components >= 6,
                   "NonlinearStatic: position fields require six components");

    model::Field current = reference;

    for (Index i = 0; i < current.rows; ++i) {
        for (Index d = 0; d < 3; ++d) {
            current(i, d) = reference(i, d) + displacement(i, d);
        }
        for (Index d = 3; d < 6; ++d) {
            current(i, d) = displacement(i, d);
        }
    }

    return current;
}

model::Field subtract_field(
    const model::Field& lhs,
    const model::Field& rhs,
    const std::string&  name
) {
    model::Field result = lhs;
    result.name = name;
    result -= rhs;
    return result;
}

Precision calculate_relative_force_residual(
    const DynamicVector& reduced_residual,
    Precision            reference_force
) {
    const Precision residual_force = reduced_residual.size() > 0
        ? reduced_residual.lpNorm<Eigen::Infinity>()
        : Precision(0);

    if (reference_force > Precision(0)) {
        return residual_force / reference_force;
    }

    // Without a mechanical reference load, use the absolute force residual.
    // An arbitrarily small roundoff residual must not become infinity.
    return residual_force;
}

} // namespace

/**
 * Follows nonlinear equilibrium using current model loads and prescriptions.
 *
 * The load case owns its initial and target external conditions.
 * Each trial evaluates condition-defined interpolation at its actual load
 * factor; affine prescribed displacements retain their existing constraints.
 * Incremental load control or arc-length control solves the reduced residual
 * using updated structural tangents and the established contact contributions.
 * Follower loads and structural-coupling redistribution contribute their
 * analytic load tangent df/du, which is subtracted from the structural tangent
 * and selects the general direct solver because it is not symmetrized.
 *
 * Trial material state is separate from condition history and is accepted only
 * with a converged increment. Global fields and requested output are recovered
 * for accepted states, then temporary geometry/state handles and element caches
 * are restored according to the existing nonlinear lifecycle. The analysis
 * retains solver and path settings, never a copy of condition definitions.
 */
void NonlinearStatic::run() {
    output.set_nonlinear(true);
    // Apply step-specific defaults only when no output variables were requested
    if (output.empty()) {
        using io::writer::OutputField;
        output.request({
            {OutputField::DISPLACEMENT   , model::FieldDomain::NODE},
            {OutputField::STRAIN         , model::FieldDomain::NODE},
            {OutputField::STRESS         , model::FieldDomain::NODE},
            {OutputField::PEEQ           , model::FieldDomain::NODE},
            {OutputField::STRESS_TOP     , model::FieldDomain::NODE},
            {OutputField::STRESS_BOT     , model::FieldDomain::NODE},
            {OutputField::EXTERNAL_FORCES, model::FieldDomain::NODE},
            {OutputField::INTERNAL_FORCES, model::FieldDomain::NODE},
            {OutputField::REACTION_FORCES, model::FieldDomain::NODE},
            {OutputField::LAMBDA         , model::FieldDomain::UNKNOWN}
        });
    }

    logging::info(true, "");
    logging::info(true, "");
    logging::info(true, "===============================================================================================");
    logging::info(true, "NONLINEAR STATIC ANALYSIS");
    logging::info(true, "===============================================================================================");
    logging::info(true, "");

    logging::error(step_period > Precision(0) && std::isfinite(step_period),
        "NONLINEARSTATIC requires a positive finite STEP PERIOD");
    logging::error(max_increments > 0,
        "NONLINEARSTATIC requires MAX_INCREMENTS > 0");
    logging::error(initial_increment > Precision(0),
        "NONLINEARSTATIC requires INITIAL_INCREMENT > 0");
    logging::error(minimum_increment > Precision(0),
        "NONLINEARSTATIC requires MINIMUM_INCREMENT > 0");
    logging::error(maximum_increment >= minimum_increment,
        "NONLINEARSTATIC requires MAXIMUM_INCREMENT >= MINIMUM_INCREMENT");
    logging::error(initial_increment >= minimum_increment &&
                   initial_increment <= maximum_increment,
        "NONLINEARSTATIC requires INITIAL_INCREMENT between MINIMUM_INCREMENT and MAXIMUM_INCREMENT");
    logging::error(max_iterations > 0,
        "NONLINEARSTATIC requires MAXITER > 0");
    logging::error(tolerance > Precision(0),
        "NONLINEARSTATIC requires TOL > 0");
    logging::error(arc_length_psi >= Precision(0),
        "NONLINEARSTATIC requires ARC_LENGTH_PSI >= 0");
    logging::error(growth_factor > Precision(0),
        "NONLINEARSTATIC requires GROWTH_FACTOR > 0");
    logging::error(cutback_factor > Precision(0) && cutback_factor < Precision(1),
        "NONLINEARSTATIC requires CUTBACK_FACTOR between 0 and 1");
    logging::error(fast_iterations > 0,
        "NONLINEARSTATIC requires FAST_ITERATIONS > 0");
    logging::error(slow_iterations >= fast_iterations,
        "NONLINEARSTATIC requires SLOW_ITERATIONS >= FAST_ITERATIONS");
    logging::error(maximum_cutbacks > 0,
        "NONLINEARSTATIC requires MAXIMUM_CUTBACKS > 0");
    logging::error(constraint_method != ConstraintTransformer::Method::Lagrange,
        "NONLINEARSTATIC supports only NULLSPACE and ELIMINATION constraints");
    logging::error(method == solver::DIRECT,
        "NONLINEARSTATIC currently supports only DIRECT solver method");
    logging::error(model->_data->positions != nullptr,
        "NonlinearStatic: positions field not initialized");
    logging::error(model->_data->positions_reference != nullptr,
        "NonlinearStatic: positions_reference field not initialized");

    const model::Field reference_positions = *model->_data->positions_reference;

    // Recover the total displacement carried over from the previous step.
    // Reference coordinates remain unchanged so elastic strain is retained.
    model::Field initial_displacement = *model->_data->positions;
    for (Index node = 0; node < initial_displacement.rows; ++node) {
        for (Index dof = 0; dof < 3; ++dof) {
            initial_displacement(node, dof) -= reference_positions(node, dof);
        }
    }

    model->assign_sections();
    model->step_begin();

    tools::NonlinearStateManager nonlinear_state(*model);

    // Derived nonlinear output recovery must restart from the committed
    // constitutive history before each independent post-processing operation.
    // The handler owns the recovery order; the step only supplies this state
    // preparation hook.
    output.set_before_compute([&nonlinear_state]() {
        nonlinear_state.reset_material_state();
    });

    // A predefined target temperature acts in full from the first Newton
    // evaluation; only structural loads follow the incremental load factor.
    model::Field* step_temperature = model->_data->temperature_target
        ? model->_data->temperature_target.get()
        : model->_data->temperature.get();

    // The temperature jump is not parameterized by the Riks load factor.
    // Allow Riks only when the prescribed field equals the carried base.
    if (control == NonlinearControl::ArcLength) {
        const model::Field* base_temperature = model->_data->temperature.get();
        bool changed = (step_temperature == nullptr) != (base_temperature == nullptr);
        if (!changed && step_temperature) {
            for (Index i = 0; i < step_temperature->rows; ++i) {
                if ((*step_temperature)(i, 0) != (*base_temperature)(i, 0)) {
                    changed = true;
                    break;
                }
            }
        }
        logging::error(!changed,
            "NONLINEARSTATIC RIKS: predefined temperature changes are not supported");
    }

    auto system_dofs = Timer::measure(
        [&]() { return model->build_structural_dofs(); },
        "numbering structural degrees of freedom"
    );

    // Detect configuration-dependent external loads. Follower loads depend on
    // the current positions; their analytic load tangent is generally nonsymmetric.
    bool has_follower_load = false;
    for (const auto family : bc::STRUCTURAL_LOAD_FAMILIES) {
        for (const auto* state : {&initial_conditions, &target_conditions}) {
            for (const auto& condition : state->get(family)) {
                has_follower_load = has_follower_load || condition->follower_;
            }
        }
    }

    // Follower loads change the Riks load direction with the configuration.
    // ArcLengthControl receives their current df_ext/dlambda below, in addition
    // to the analytic df_ext/du already used in the effective tangent.

    // Every load evaluation passes the active numbering and a load-tangent
    // output because follower loads must not be evaluated without their
    // linearization. Evaluations that only need the force discard the tangent.
    TripletList discarded_load_tangent;

    // Form an endpoint secant for the load-factor predictor. A carried-over
    // force already acts at lambda=0, so the direction is the difference
    // between final and initial loading. For a nonlinear amplitude this is
    // not the instantaneous derivative: load control still evaluates the
    // actual external force at each Newton trial, while Riks disallows
    // newly amplitude-driven loads to retain a proportional load direction.
    const auto global_load_start = build_step_load_matrix(Precision(0), Precision(0), system_dofs, &discarded_load_tangent);
    const auto global_load_total = build_step_load_matrix(step_period , Precision(1), system_dofs, &discarded_load_tangent);
    auto global_load_delta = subtract_field(global_load_total, global_load_start, "LOAD_DELTA");

    const DynamicVector f_total = system_dofs.reduce(global_load_delta);

    // The initial force may include large reaction-only loads. Project it
    // through the same constraint map as the Newton residual before using it
    // for relative convergence normalization.
    const DynamicVector f_initial = system_dofs.reduce(global_load_start);

    auto groups = Timer::measure(
        [&]() { return model->collect_constraints(system_dofs, target_conditions); },
        "building constraints"
    );

    report_constraint_groups(groups);
    auto equations = groups.flatten();

    // Express constraints relative to the carried-over total displacement:
    // C (u - u_initial) = d - C u_initial. Suppress roundoff from near-exact
    // cancellation so an already satisfied Riks constraint stays homogeneous.
    const Precision rhs_tolerance = constraint::NullSpaceOptions{}.feasibility_tolerance;
    for (auto& equation : equations) {
        Precision rhs_scale = std::abs(equation.rhs);
        for (const auto& entry : equation.entries) {
            const Precision term = entry.coeff * initial_displacement(entry.node_id, entry.dof);
            equation.rhs -= term;
            rhs_scale += std::abs(term);
        }
        if (std::abs(equation.rhs) <= rhs_tolerance * rhs_scale) {
            equation.rhs = Precision(0);
        }
    }

    const Index n_active   = system_dofs.size();

    // Element connectivity and active numbering remain fixed throughout this
    // step. Reuse their pattern while assembling contact couplings separately.
    const auto tangent_pattern = Timer::measure(
        [&]() { return system_dofs.pattern(model->_data->elements); },
        "building nonlinear tangent sparsity pattern"
    );

    BooleanMatrix support_mask(
        system_dofs.nodes(),
        system_dofs.width()
    );
    support_mask.setConstant(false);

    for (const auto& eq : groups.supports) {
        for (const auto& e : eq.entries) {
            if (e.node_id >= 0
                && e.node_id < support_mask.rows()
                && e.dof < support_mask.cols()
                && system_dofs(e.node_id, e.dof) != -1) {
                support_mask(e.node_id, e.dof) = true;
            }
        }
    }

    auto transformer = Timer::measure(
        [&]() {
            ConstraintTransformer::Options options;
            options.method = constraint_method;

            return std::make_unique<ConstraintTransformer>(
                equations,
                system_dofs,
                n_active,
                options
            );
        },
        "building constraint transformer"
    );

    logging::info(true                    , "");
    logging::info(true                    , "Constraint summary");
    logging::up();
    logging::info(true                    , "m (rows of C)     : "   , transformer->report().equations);
    logging::info(true                    , "n (cols of C)     : "   , transformer->report().dofs);
    logging::info(true                    , "rank(C)           : "   , transformer->rank());
    logging::info(true                    , "method            : "   , transformer->method_name());
    logging::info(true                    , "solver unknowns   : "   , transformer->unknowns());
    logging::info(true                    , "homogeneous       : "   , transformer->homogeneous() ? "true" : "false");
    logging::info(true                    , "feasible          : "   , transformer->feasible()    ? "true" : "false");
    logging::info(!transformer->feasible(), "residual ||C u - d|| : ", transformer->report().residual_norm);
    logging::down();

    DynamicVector       q_total      = DynamicVector::Zero(transformer->unknowns());
    const DynamicVector u_initial    = system_dofs.reduce(initial_displacement);
    const DynamicVector u_particular = transformer->recover_displacement(q_total);

    logging::error(control != NonlinearControl::ArcLength || transformer->homogeneous(),
        "NONLINEARSTATIC ARC LENGTH does not support prescribed displacements");

    auto recover_total_displacement = [&](const DynamicVector& q, Precision lambda) -> DynamicVector {
        return u_initial + lambda * u_particular + transformer->recover_increment(q);
    };

    DynamicVector u_total = recover_total_displacement(q_total, Precision(0));

    DynamicVector reduced_total_load;
    transformer->project_vector(f_total, reduced_total_load);

    const DynamicVector reduced_initial_load = transformer->project_vector(f_initial);
    // A resumed step may have no load increment. Retain its active starting
    // force as a reference without letting constrained reactions mask imbalance.
    const Precision initial_force_scale = reduced_initial_load.size() > 0
        ? reduced_initial_load.lpNorm<Eigen::Infinity>()
        : Precision(0);

    model::Field displacement = system_dofs.expand(u_total);

    auto update_positions = [&]() {
        displacement = system_dofs.expand(u_total);
        *model->_data->positions = current_positions_from_displacement(
            reference_positions,
            displacement
        );
    };

    update_positions();

    Precision load_factor = Precision(0);

    // Load-controlled structural tangents use the symmetric-indefinite direct
    // path whenever contact does not require a general matrix. Finite-strain J2
    // exposes the symmetric part of its exact constitutive derivative, matching
    // the symmetric-solver strategy used by CalculiX. The tangent can still be
    // indefinite near compression, limit points or buckling, so SPD is not assumed.
    // Arc length uses a nonsymmetric augmented system and contact may also be
    // nonsymmetric, so those paths keep the general solver. The analytic load
    // tangent of follower loads is nonsymmetric as well and is never
    // symmetrized, so it also selects the general solver.
    const auto matrix_type =
        control == NonlinearControl::LoadControl
        && model->_data->contacts.empty()
        && !has_follower_load
            ? solver::DirectSolverMatrixType::Symmetric
            : solver::DirectSolverMatrixType::General;

    logging::info(true, "");
    logging::info(true, "Solver: ", solver::get_solver_name(device, method, matrix_type));
    logging::info(true, "Control: ",
        control == NonlinearControl::ArcLength ? "ARC LENGTH" : "LOAD CONTROL");
    logging::info(true, "");
    logging::info(true, " inc iter      lambda      rel_force          rel_du   ls   asm_ms solve_ms");
    logging::info(true, "----------------------------------------------------------------------------");

    writer->add_loadcase(id, io::writer::WriterStepType::Static);

    Index         last_converged_increment = 0;
    Precision     residual_reference_force = Precision(0);
    Precision     fixed_temperature_force   = Precision(0);
    Precision     current_evaluation_lambda = Precision(0);
    const bool debug = nonlinear_debug::enabled();
    std::size_t debug_eval = 0;
    if (debug) nonlinear_debug::log("STEP start unknowns=", transformer->unknowns(),
        " tol=", tolerance, " maxiter=", max_iterations,
        " u_particular_norm=", u_particular.norm(), " u_initial_norm=", u_initial.norm(),
        " load_direction_norm=", reduced_total_load.norm());
    DynamicVector increment_start_displacement = u_total;

    auto assemble_state = [&](const DynamicVector& q,
                              Precision            lambda,
                              DynamicVector&       residual,
                              SparseMatrix&        tangent,
                              SparseMatrix*        full_tangent) {
        nonlinear_state.reset_material_state();
        if (debug) nonlinear_debug::log("EVAL id=", ++debug_eval,
            " kind=tangent", " lambda=", lambda, " q_norm=", q.norm(),
            " full_tangent_requested=", full_tangent != nullptr);

        const DynamicVector u_evaluation = recover_total_displacement(q, lambda);
        const model::Field displacement_evaluation =
            system_dofs.expand(u_evaluation);

        *model->_data->positions = current_positions_from_displacement(
            reference_positions,
            displacement_evaluation
        );

        model::Field element_mat = model->_data->create_field_(
            "ELEMENT_INTERNAL_FORCES", model::FieldDomain::ELEMENT_NODAL, 6, false);

        SparseMatrix    Kt;
        model::NodeData internal_mat;
        DynamicVector debug_element_force;

        const bool logging_was_enabled = logging::is_enabled();
        logging::disable();

        try {
            Kt = model->build_tangent_stiffness_matrix(
                system_dofs,
                element_mat,
                displacement_evaluation,
                step_temperature,
                displacement_evaluation,
                step_temperature,
                nullptr,
                true,
                &tangent_pattern
            );
            internal_mat = element_mat.nodal_sum(*model->_data, "INTERNAL_FORCES");
            if (debug) debug_element_force = system_dofs.reduce(internal_mat);
            model->build_contact_force(system_dofs, internal_mat, &Kt);
        } catch (...) {
            if (logging_was_enabled) logging::enable();
            throw;
        }

        if (logging_was_enabled) logging::enable();

        // Every Newton trial evaluates the condition-defined transition at
        // the actual trial load factor. Do not multiply the assembled load by
        // lambda again: apply() has already interpolated start and target values.
        // The same evaluation returns the analytic load tangent df/du.
        TripletList load_tangent_entries;
        const auto  external_mat = build_step_load_matrix(lambda * step_period, lambda, system_dofs, &load_tangent_entries);

        // The external load enters the residual r = f_ext - f_int with a
        // positive sign, so its derivative is subtracted from the structural
        // tangent: K_eff = K_t - df/du. Load-tangent entries outside the
        // element pattern, such as dense coupling blocks, extend the matrix.
        if (!load_tangent_entries.empty()) {
            SparseMatrix load_tangent(Kt.rows(), Kt.cols());
            load_tangent.setFromTriplets(load_tangent_entries.begin(), load_tangent_entries.end());
            Kt -= load_tangent;
        }

        if (regularize_zero_stiffness_rows) {
            regularise_stiffness(Kt, zero_stiffness_regularization_alpha);
        }

        const DynamicVector internal_force =
            system_dofs.reduce(internal_mat);
        const DynamicVector external_force =
            system_dofs.reduce(external_mat);
        const DynamicVector full_residual = external_force - internal_force;

        transformer->project_vector(full_residual, residual);
        if (debug) nonlinear_debug::log("RESIDUAL id=", debug_eval,
            " lambda=", lambda, " external_l2=", external_force.norm(),
            " structural_l2=", debug_element_force.norm(),
            " contact_l2=", (internal_force - debug_element_force).norm(),
            " full_l2=", full_residual.norm(), " reduced_l2=", residual.norm(),
            " reduced_inf=", residual.size() ? residual.lpNorm<Eigen::Infinity>() : Precision(0),
            " reference_force=", residual_reference_force,
            " u_inf=", u_evaluation.size() ? u_evaluation.lpNorm<Eigen::Infinity>() : Precision(0));

        if (full_tangent) *full_tangent = Kt;
        tangent = transformer->assemble_system_matrix(Kt);
        if (debug) {
            const DynamicVector diag = tangent.diagonal();
            nonlinear_debug::log("TANGENT id=", debug_eval, " rows=", tangent.rows(),
                " nnz=", tangent.nonZeros(),
                " min_abs_diag=", diag.size() ? diag.cwiseAbs().minCoeff() : Precision(0),
                " max_abs_diag=", diag.size() ? diag.cwiseAbs().maxCoeff() : Precision(0));
        }

        logging::error(residual.allFinite(),
            "Reduced residual contains NaN/Inf entries");
    };

    // Last two accepted reduced solutions for the linear secant predictor.
    // Attempted steps and line-search trials must never modify this history.
    DynamicVector previous_accepted_q;
    DynamicVector increment_start_q;
    Precision previous_accepted_lambda = Precision(0);
    Precision increment_start_lambda = Precision(0);
    bool has_previous_accepted_state = false;

    auto evaluate = [&](const DynamicVector& q,
                        Precision            lambda,
                        DynamicVector&       residual,
                        SparseMatrix&        tangent) {
        current_evaluation_lambda = lambda;
        assemble_state(q, lambda, residual, tangent, nullptr);
    };

    auto evaluate_residual = [&](const DynamicVector& q,
                                 Precision            lambda,
                                 DynamicVector&       residual) {
        current_evaluation_lambda = lambda;
        nonlinear_state.reset_material_state();
        if (debug) nonlinear_debug::log("EVAL id=", ++debug_eval,
            " kind=residual", " lambda=", lambda, " q_norm=", q.norm());

        const DynamicVector u_evaluation = recover_total_displacement(q, lambda);
        const model::Field displacement_evaluation =
            system_dofs.expand(u_evaluation);

        *model->_data->positions = current_positions_from_displacement(
            reference_positions,
            displacement_evaluation
        );

        model::Field element_mat = model->_data->create_field_(
            "ELEMENT_INTERNAL_FORCES", model::FieldDomain::ELEMENT_NODAL, 6, false);

        model::NodeData internal_mat;
        DynamicVector debug_element_force;

        const bool logging_was_enabled = logging::is_enabled();
        logging::disable();

        try {
            model->build_internal_force(
                element_mat,
                displacement_evaluation,
                step_temperature,
                &displacement_evaluation,
                step_temperature,
                true
            );
            internal_mat = element_mat.nodal_sum(*model->_data, "INTERNAL_FORCES");
            if (debug) debug_element_force = system_dofs.reduce(internal_mat);
            model->build_contact_force(system_dofs, internal_mat);
        } catch (...) {
            if (logging_was_enabled) logging::enable();
            throw;
        }

        if (logging_was_enabled) logging::enable();

        const DynamicVector internal_force =
            system_dofs.reduce(internal_mat);

        // Every Newton trial evaluates the condition-defined transition at
        // the actual trial load factor. Do not multiply the assembled load by
        // lambda again: apply() has already interpolated start and target values.
        TripletList discarded_tangent;
        const auto  external_mat = build_step_load_matrix(lambda * step_period, lambda, system_dofs, &discarded_tangent);
        const DynamicVector external_force =
            system_dofs.reduce(external_mat);
        const DynamicVector full_residual = external_force - internal_force;

        transformer->project_vector(full_residual, residual);
        if (debug) nonlinear_debug::log("RESIDUAL id=", debug_eval,
            " lambda=", lambda, " external_l2=", external_force.norm(),
            " structural_l2=", debug_element_force.norm(),
            " contact_l2=", (internal_force - debug_element_force).norm(),
            " full_l2=", full_residual.norm(), " reduced_l2=", residual.norm(),
            " reduced_inf=", residual.size() ? residual.lpNorm<Eigen::Infinity>() : Precision(0),
            " reference_force=", residual_reference_force,
            " u_inf=", u_evaluation.size() ? u_evaluation.lpNorm<Eigen::Infinity>() : Precision(0));

        logging::error(residual.allFinite(),
            "Reduced residual contains NaN/Inf entries");
    };

    auto linear_solve = [&](const SparseMatrix& tangent,
                            const DynamicVector& rhs) {
        SparseMatrix matrix = tangent;

        DynamicVector solution;
        const bool logging_was_enabled = logging::is_enabled();
        logging::disable();

        try {
            solution = solver::solve(
                device,
                method,
                matrix,
                rhs,
                matrix_type
            );
        } catch (...) {
            if (logging_was_enabled) logging::enable();
            throw;
        }

        if (logging_was_enabled) logging::enable();
        if (debug) nonlinear_debug::log("LINEAR_SOLVE id=", debug_eval,
            " rhs_l2=", rhs.norm(), " solution_l2=", solution.norm(),
            " relative_residual=", (tangent * solution - rhs).norm() /
                std::max(rhs.norm(), std::numeric_limits<Precision>::min()),
            " finite=", solution.allFinite());
        return solution;
    };

    auto predictor = [&](DynamicVector& q,
                         Precision      lambda,
                         Precision      target_lambda) {
        if (q.size() == 0) return;

        // Estimate the next equilibrium displacement from the last two
        // accepted load increments, without assembling or solving a tangent.
        // A rejected increment never updates previous_accepted_q/lambda.
        const bool can_extrapolate =
            has_previous_accepted_state &&
            previous_accepted_q.size() == q.size() &&
            lambda > previous_accepted_lambda;

        if (can_extrapolate && transformer->homogeneous()) {
            const Precision scale =
                (target_lambda - lambda) / (lambda - previous_accepted_lambda);
            q += scale * (q - previous_accepted_q);

            // For homogeneous constraints T^T(f - K u_p) = T^T f.
            // Keep the same residual normalization as the tangent predictor
            // without the otherwise unnecessary stiffness assembly.
            residual_reference_force = std::max({
                initial_force_scale,
                std::abs(target_lambda) * reduced_total_load.lpNorm<Eigen::Infinity>(),
                fixed_temperature_force
            });
            return;
        }

        // First increment: use the original tangent predictor. For prescribed
        // displacements, K is also needed for the residual reference force
        // T^T(f - K u_particular), even when the displacement is extrapolated.
        DynamicVector accepted_residual;
        SparseMatrix accepted_tangent;
        SparseMatrix accepted_full_tangent;

        nonlinear_state.begin_contact_trial();
        try {
            assemble_state(
                q, lambda, accepted_residual,
                accepted_tangent, &accepted_full_tangent
            );
        } catch (...) {
            nonlinear_state.rollback_contact_trial();
            throw;
        }
        nonlinear_state.rollback_contact_trial();

        const DynamicVector predictor_rhs =
            transformer->assemble_system_rhs(accepted_full_tangent, f_total);
        // A temperature jump can drive Newton even when the mechanical load
        // increment is zero. Retain the starting residual as the normalization
        // scale so its relative force residual remains finite.
        if (step_temperature != model->_data->temperature.get()) {
            fixed_temperature_force = std::max(
                fixed_temperature_force,
                accepted_residual.lpNorm<Eigen::Infinity>());
        }
        residual_reference_force = std::max({
            initial_force_scale,
            std::abs(target_lambda) * predictor_rhs.lpNorm<Eigen::Infinity>(),
            fixed_temperature_force
        });

        if (can_extrapolate) {
            const Precision scale =
                (target_lambda - lambda) / (lambda - previous_accepted_lambda);
            q += scale * (q - previous_accepted_q);
            return;
        }

        const DynamicVector dq_dlambda =
            linear_solve(accepted_tangent, predictor_rhs);
        q += (target_lambda - lambda) * dq_dlambda;
    };

    auto matrix_solve = [&](const SparseMatrix& tangent,
                            const DynamicMatrix& rhs) {
        SparseMatrix matrix = tangent;

        DynamicMatrix solution;
        const bool logging_was_enabled = logging::is_enabled();
        logging::disable();

        try {
            solution = solver::solve(
                device,
                method,
                matrix,
                rhs,
                matrix_type
            );
        } catch (...) {
            if (logging_was_enabled) logging::enable();
            throw;
        }

        if (logging_was_enabled) logging::enable();
        if (debug) nonlinear_debug::log("LINEAR_SOLVE id=", debug_eval,
            " rhs_l2=", rhs.norm(), " solution_l2=", solution.norm(),
            " relative_residual=", (tangent * solution - rhs).norm() /
                std::max(rhs.norm(), std::numeric_limits<Precision>::min()),
            " finite=", solution.allFinite());
        return solution;
    };

    auto residual_norm = [&](const DynamicVector& residual,
                             Precision            lambda) {
        (void) lambda;
        return calculate_relative_force_residual(
            residual,
            residual_reference_force
        );
    };

    auto correction_norm = [&](const DynamicVector& q,
                               const DynamicVector& dq) {
        const DynamicVector du = transformer->recover_increment(dq);
        const DynamicVector u_after = recover_total_displacement(
            q + dq,
            current_evaluation_lambda
        );
        const DynamicVector increment_displacement =
            u_after - increment_start_displacement;

        const Precision correction_max = du.size() > 0
            ? du.lpNorm<Eigen::Infinity>()
            : Precision(0);
        const Precision increment_max = increment_displacement.size() > 0
            ? increment_displacement.lpNorm<Eigen::Infinity>()
            : Precision(0);
        const Precision total_max = u_after.size() > 0
            ? u_after.lpNorm<Eigen::Infinity>()
            : Precision(0);

        // When a step carries an equilibrated displacement but changes no
        // load, its displacement increment can be as small as the Newton
        // correction itself. Normalizing by that increment alone yields a
        // spurious relative correction of one and prevents convergence.
        // Include the existing total displacement as a stable scale.
        const Precision displacement_scale = std::max(increment_max, total_max);
        if (displacement_scale > Precision(0)) {
            return correction_max / displacement_scale;
        }

        return correction_max == Precision(0)
            ? Precision(0)
            : std::numeric_limits<Precision>::infinity();
    };

    auto on_iteration = [&](Index     increment,
                            Index     iteration,
                            Precision lambda,
                            Precision residual_norm_value,
                            Precision correction_norm_value,
                            Index     line_search_iterations,
                            Time      assembly_ms,
                            Time      solve_ms) {
        logging::info(
            true,
            std::setw(4), increment,
            std::setw(5), iteration,
            std::scientific, std::setprecision(3),
            std::setw(12), lambda,
            std::setw(15), residual_norm_value,
            std::setw(15), correction_norm_value,
            std::setw(5), line_search_iterations,
            std::fixed, std::setprecision(1),
            std::setw(9), assembly_ms,
            std::setw(9), solve_ms
        );
    };

    auto on_increment = [&](Index                increment,
                            const DynamicVector& q,
                            Precision            lambda) {
        last_converged_increment = increment;

        q_total     = q;
        load_factor = lambda;
        u_total     = recover_total_displacement(q_total, lambda);

        update_positions();

        // Internal/external/reaction forces are primary equilibrium fields.
        // Stress, strain and any other constitutive result are intentionally
        // absent here and are recovered by the output handler only if requested.
        model::Field increment_element = model->_data->create_field_(
            "ELEMENT_INTERNAL_FORCES", model::FieldDomain::ELEMENT_NODAL, 6, false);

        nonlinear_state.reset_material_state();
        model->build_internal_force(
            increment_element,
            displacement,
            step_temperature,
            &displacement,
            step_temperature,
            true
        );

        model::NodeData increment_internal = increment_element.nodal_sum(*model->_data, "INTERNAL_FORCES");
        model->build_contact_force(system_dofs, increment_internal);

        TripletList discarded_tangent;
        auto        increment_external = build_step_load_matrix(lambda * step_period, lambda, system_dofs, &discarded_tangent);

        auto increment_reaction_full = subtract_field(
            increment_internal,
            increment_external,
            "REACTION_FORCES_RAW"
        );
        auto increment_reactions = mattools::mask_field(
            increment_reaction_full,
            support_mask,
            "REACTION_FORCES"
        );

        model::Field lambda_field{
            "LAMBDA",
            model::FieldDomain::UNKNOWN,
            1,
            1
        };
        lambda_field(0) = lambda;

        using io::writer::OutputField;

        output.begin_frame(lambda, "_" + std::to_string(increment));
        output.provide(OutputField::DISPLACEMENT,        displacement);
        output.provide(OutputField::EXTERNAL_FORCES,     increment_external);
        output.provide(OutputField::INTERNAL_FORCES,     increment_internal);
        output.provide(OutputField::REACTION_FORCES,     increment_reactions);
        if (step_temperature) {
            output.provide(OutputField::TEMPERATURE, *step_temperature);
        }
        output.provide(OutputField::LAMBDA,              lambda_field);
        output.write_frame(*writer, model->_data.get());
    };

    auto begin_increment_trial = [&]() {
        // Snapshot the accepted state before predictor/Newton may modify q_total.
        increment_start_q = q_total;
        increment_start_lambda = load_factor;
        increment_start_displacement =
            recover_total_displacement(q_total, load_factor);
        nonlinear_state.reset_material_state();
        nonlinear_state.begin_contact_trial();
    };

    auto commit_increment_trial = [&]() {
        if (control == NonlinearControl::LoadControl) {
            // The new converged q_total is already stored by LoadControl; the
            // beginning-of-increment snapshot becomes the previous accepted q.
            previous_accepted_q = std::move(increment_start_q);
            previous_accepted_lambda = increment_start_lambda;
            has_previous_accepted_state = true;
        }

        nonlinear_state.commit_contact_trial();
        nonlinear_state.commit_material_state();
    };

    auto rollback_increment_trial = [&]() {
        nonlinear_state.rollback_contact_trial();
        nonlinear_state.reset_material_state();
    };

    auto begin_line_search_trial = [&]() {
        nonlinear_state.begin_contact_trial();
    };

    auto commit_line_search_trial = [&]() {
        nonlinear_state.commit_contact_trial();
    };

    auto rollback_line_search_trial = [&]() {
        nonlinear_state.rollback_contact_trial();
    };

    auto update_active_set = [&](const DynamicVector& q,
                                 Precision            lambda) {
        if (model->_data->contacts.empty()) return true;

        nonlinear_state.begin_contact_trial();

        try {
            DynamicVector active_set_residual;
            SparseMatrix  active_set_tangent;

            assemble_state(
                q,
                lambda,
                active_set_residual,
                active_set_tangent,
                nullptr
            );
        } catch (...) {
            nonlinear_state.rollback_contact_trial();
            throw;
        }

        const bool unchanged = nonlinear_state.update_contact_active_set();
        if (debug) nonlinear_debug::log("AL_CHECK lambda=", lambda, " unchanged=", unchanged);
        nonlinear_state.commit_contact_trial();
        return unchanged;
    };

    bool        converged      = false;
    std::string failure_reason = "NONE";

    const Index configured_max_iterations = max_iterations;
    const Index configured_max_increments = max_increments;
    const Index configured_slow_iterations = slow_iterations;

    if (control == NonlinearControl::LoadControl) {
        tools::LoadControl load_control;

        load_control.maximum_iterations = configured_max_iterations;
        load_control.tolerance          = tolerance;

        // Share increment limits, adaptive growth and retry diagnostics with
        // arc-length control while leaving load-factor targets in LoadControl.
        auto& increments = load_control.increment_manager;
        increments.maximum_increments = configured_max_increments;
        increments.initial_increment  = initial_increment;
        increments.minimum_increment  = minimum_increment;
        increments.maximum_increment  = maximum_increment;
        increments.growth_factor      = growth_factor;
        increments.cutback_factor     = cutback_factor;
        increments.fast_iterations    = fast_iterations;
        increments.slow_iterations    = configured_slow_iterations;
        increments.maximum_cutbacks   = maximum_cutbacks;
        increments.adaptive           = adaptive_increments;

        load_control.begin_increment_trial    = begin_increment_trial;
        load_control.commit_increment_trial   = commit_increment_trial;
        load_control.rollback_increment_trial = rollback_increment_trial;

        load_control.begin_line_search_trial    = begin_line_search_trial;
        load_control.commit_line_search_trial   = commit_line_search_trial;
        load_control.rollback_line_search_trial = rollback_line_search_trial;

        load_control.update_active_set = update_active_set;

        converged = load_control.solve(
            q_total,
            load_factor,
            evaluate,
            linear_solve,
            residual_norm,
            correction_norm,
            on_iteration,
            on_increment,
            predictor,
            evaluate_residual
        );

        failure_reason = load_control.failure_reason();
    } else {
        tools::ArcLengthControl arc_length_control;

        arc_length_control.maximum_iterations = configured_max_iterations;
        arc_length_control.tolerance          = tolerance;
        arc_length_control.psi                = arc_length_psi;

        // Arc-length increments represent path radii rather than load-factor
        // changes. The shared manager controls only their magnitude and retries.
        auto& increments = arc_length_control.increment_manager;
        increments.maximum_increments    = configured_max_increments;
        increments.initial_increment     = initial_increment;
        increments.minimum_increment     = minimum_increment;
        increments.maximum_increment     = maximum_increment;
        increments.growth_factor         = growth_factor;
        increments.cutback_factor        = cutback_factor;
        increments.severe_cutback_factor = cutback_factor;
        increments.fast_iterations       = fast_iterations;
        increments.slow_iterations       = configured_slow_iterations;
        increments.maximum_cutbacks      = maximum_cutbacks;
        increments.adaptive              = adaptive_increments;

        arc_length_control.begin_increment_trial    = begin_increment_trial;
        arc_length_control.commit_increment_trial   = commit_increment_trial;
        arc_length_control.rollback_increment_trial = rollback_increment_trial;

        arc_length_control.update_active_set = update_active_set;

        if (has_follower_load) {
            // At fixed geometry the allowed Riks load histories are affine in
            // lambda: continued loads stay constant, removed loads ramp down,
            // and newly added loads ramp up. Thus the endpoint difference is
            // the exact partial derivative df_ext/dlambda at the current q.
            // This geometry must match the one used for K_eff = Kt - df_ext/du.
            arc_length_control.load_derivative =
                [&](const DynamicVector& q, Precision lambda) -> DynamicVector {
                    const DynamicVector u_evaluation = recover_total_displacement(q, lambda);
                    const model::Field displacement_evaluation =
                        system_dofs.expand(u_evaluation);
                    *model->_data->positions = current_positions_from_displacement(
                        reference_positions, displacement_evaluation);

                    // Follower loads require a tangent output even when only
                    // their forces are needed. These triplets are discarded.
                    TripletList start_tangent;
                    TripletList end_tangent;
                    const auto start_load = build_step_load_matrix(
                        Precision(0), Precision(0), system_dofs, &start_tangent);
                    const auto end_load = build_step_load_matrix(
                        step_period, Precision(1), system_dofs, &end_tangent);
                    const auto load_delta = subtract_field(
                        end_load, start_load, "CURRENT_LOAD_DELTA");
                    const DynamicVector full_derivative =
                        system_dofs.reduce(load_delta);

                    DynamicVector reduced_derivative;
                    transformer->project_vector(full_derivative, reduced_derivative);
                    return reduced_derivative;
                };
        }

        residual_reference_force = std::max(
            initial_force_scale,
            reduced_total_load.lpNorm<Eigen::Infinity>()
        );

        converged = arc_length_control.solve(
            q_total,
            load_factor,
            reduced_total_load,
            evaluate,
            linear_solve,
            matrix_solve,
            residual_norm,
            correction_norm,
            on_iteration,
            on_increment
        );

        failure_reason = arc_length_control.failure_reason();
    }

    logging::error(converged,
        "NONLINEARSTATIC failed: ", failure_reason);

    update_positions();

    model::Field final_element = model->_data->create_field_(
        "ELEMENT_INTERNAL_FORCES", model::FieldDomain::ELEMENT_NODAL, 6, false);

    nonlinear_state.reset_material_state();
    auto final_Kt = Timer::measure(
        [&]() {
            return model->build_tangent_stiffness_matrix(
                system_dofs,
                final_element,
                displacement,
                step_temperature,
                displacement,
                step_temperature,
                nullptr,
                true,
                &tangent_pattern
            );
        },
        "assembling final nonlinear tangent stiffness K_t and internal force"
    );

    model::NodeData final_internal = final_element.nodal_sum(*model->_data, "INTERNAL_FORCES");
    model->build_contact_force(system_dofs, final_internal, &final_Kt);

    if (!stiffness_file.empty()) {
        if (regularize_zero_stiffness_rows) {
            regularise_stiffness(final_Kt, zero_stiffness_regularization_alpha);
        }

        auto final_A = transformer->assemble_system_matrix(final_Kt);

        io::writer::write_mtx(stiffness_file + "_Kt.mtx", final_Kt);
        io::writer::write_mtx(stiffness_file + "_A.mtx", final_A);
    }

    // Preserve the accepted path time, not merely the nominal step limit.
    TripletList discarded_final_tangent;
    auto        global_load_final = build_step_load_matrix(load_factor * step_period, load_factor, system_dofs, &discarded_final_tangent);
    committed_structural_load = std::make_shared<model::Field>(global_load_final);
    auto reaction_full = subtract_field(
        final_internal,
        global_load_final,
        "REACTION_FORCES_RAW"
    );

    auto reaction_masked = mattools::mask_field(
        reaction_full,
        support_mask,
        "REACTION_FORCES"
    );

    const Index final_frame = last_converged_increment > 0
        ? last_converged_increment + 1
        : 1;

    using io::writer::OutputField;

    // The final state is another regular result frame. Supplying the same basis
    // fields as accepted increments keeps all requested constitutive recovery
    // in one dependency-driven path.
    model::Field final_lambda{
        "LAMBDA",
        model::FieldDomain::UNKNOWN,
        1,
        1
    };
    final_lambda(0) = load_factor;

    output.begin_frame(load_factor, "_" + std::to_string(final_frame));
    output.provide(OutputField::DISPLACEMENT,        displacement);
    output.provide(OutputField::EXTERNAL_FORCES,     global_load_final);
    output.provide(OutputField::INTERNAL_FORCES,     final_internal);
    output.provide(OutputField::REACTION_FORCES,     reaction_masked);
    if (step_temperature) {
        output.provide(OutputField::TEMPERATURE, *step_temperature);
    }
    output.provide(OutputField::LAMBDA,              final_lambda);
    output.write_frame(*writer, model->_data.get());

    // Commit the converged total configuration for the next RESUME step.
    commit_state(displacement);
    model->step_end();
}

} // namespace loadcase
} // namespace fem
