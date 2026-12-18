/**
 * @file steady_state_heat_transfer.cpp
 * @brief Solves stationary heat transfer on the compiled FEM model.
 *
 * The formulation integrates heat conduction in the reference configuration
 * and adds Newton-cooling surface contributions to the same scalar operator.
 * Absolute nodal temperatures are prescribed through affine constraint
 * equations. The existing sparse solver and constraint transformer solve the
 * resulting linear system; no separate thermal linear algebra is introduced.
 * Active surface radiation makes the balance nonlinear; it is then solved
 * with the common Newton kernel on the consistently linearized system.
 *
 * @see SteadyStateHeatTransfer
 * @see model::Model::build_thermal_load_matrix
 */

#include "steady_state_heat_transfer.h"
#include "tools/newton_solver.h"

#include "../bc/thermal/radiation.h"
#include "../core/config.h"
#include "../core/logging.h"
#include "../core/timer.h"
#include "../mattools/all_finite.h"
#include "../model/model.h"
#include "../solve/get_solver_name.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace fem::loadcase {

using constraint::ConstraintTransformer;

/**
 * Solves the end-of-step stationary balance (K_cond + K_film) T = q.
 *
 * One temperature DOF is numbered for each node participating in a thermal
 * element. Surface heat flux supplies prescribed input, and convection adds
 * both a Robin matrix and an ambient-temperature source. Constraints prescribe
 * absolute nodal temperatures, so the recovered solution is a total field.
 * The result is placed in ModelData::temperature_target for the parser to commit
 * on successful completion, and for later structural steps to reuse.
 *
 * Only the end of the step is evaluated: Abaqus steady-state increment controls
 * are accepted by the reader but do not cause intermediate thermal solves.
 */
void SteadyStateHeatTransfer::run() {
    logging::error(!perturbation,
        "STEADYHEATTRANSFER does not support perturbation steps");
    logging::error(constraint_method != Method::Lagrange || method != solver::INDIRECT,
        "LAGRANGE constraints require a DIRECT solver");

    if (global_config.datacheck_only) {
        return;
    }

    // Apply step-specific defaults only when no output variables were requested
    if (output.empty()) {
        using io::writer::OutputField;
        output.request({
            {OutputField::TEMPERATURE, model::FieldDomain::NODE},
            {OutputField::HEAT_FLUX  , model::FieldDomain::NODE}
        });
    }

    logging::info(true, "");
    logging::info(true, "===============================================================================================");
    logging::info(true, "STEADY-STATE HEAT TRANSFER");
    logging::info(true, "===============================================================================================");
    logging::info(true, "");

    // Bind sections before integrating conductivity and surface operators
    model->assign_sections();
    model->step_begin();

    // One active scalar equation per node connected to a thermal element
    const model::SystemDofs dofs = Timer::measure(
        [&]() { return model->build_thermal_dofs(); },
        "numbering thermal degrees of freedom");

    const Index n_dofs = dofs.size();
    logging::error(n_dofs > 0,
        "STEADYHEATTRANSFER requires at least one thermal element");

    // Assemble the symmetric reference conduction and convection operators
    auto K = Timer::measure(
        [&]() { return model->build_thermal_conductivity_matrix(dofs); },
        "assembling thermal conductivity");
    K += Timer::measure(
        [&]() { return model->build_thermal_boundary_matrix(dofs, target_conditions, step_period); },
        "assembling convection operator");
    K.makeCompressed();

    // Heat input and ambient convection sources enter the thermal right-hand side
    auto loads = Timer::measure(
        [&]() { return model->build_thermal_load_matrix(target_conditions, step_period, Precision(1)); },
        "assembling thermal loads");
    const DynamicVector f = dofs.reduce(loads);

    // Prescribed absolute temperatures constrain the scalar thermal unknowns
    const auto equations = Timer::measure(
        [&]() { return model->collect_thermal_constraints(target_conditions); },
        "collecting prescribed temperatures");

    // Collect active radiation once. A zero amplitude or emissivity leaves the
    // linear conduction and convection path untouched.
    std::vector<std::pair<const bc::Radiation*, Precision>> radiation;
    for (const auto& condition : target_conditions.get(bc::RADIATION)) {
        const auto* rad = dynamic_cast<const bc::Radiation*>(condition.get());
        logging::error(rad != nullptr,
            "STEADYHEATTRANSFER: RADIATION condition has an invalid type");

        const Precision scale = rad->amplitude_ ? rad->amplitude_->evaluate(step_period) : Precision(1);
        if (rad->coefficient(scale) > Precision(0)) radiation.emplace_back(rad, scale);
    }

    // The augmented Jacobian must stay consistent with the nonlinear residual,
    // so no temperature-dependent penalty enters C T = d under radiation
    auto transformer = Timer::measure(
        [&]() {
            ConstraintTransformer::Options options;
            options.method = constraint_method;
            if (!radiation.empty()) options.lagrange_regularization = 0;
            return std::make_unique<ConstraintTransformer>(equations, dofs, n_dofs, options);
        },
        "building constraint transformer");

    logging::info(true, "");
    logging::info(true, "Constraint summary");
    logging::up();
    logging::info(true, "m (rows of C)        : ", transformer->report().equations);
    logging::info(true, "n (cols of C)        : ", transformer->report().dofs);
    logging::info(true, "rank(C)              : ", transformer->rank_known () ? std::to_string(transformer->rank()) : "not computed");
    logging::info(true, "method               : ", transformer->method_name());
    logging::info(true, "solver unknowns      : ", transformer->unknowns   ());
    logging::info(true, "homogeneous          : ", transformer->homogeneous() ? "true" : "false");
    logging::info(true, "feasible             : ", transformer->feasible   () ? "true" : "false");
    logging::info(true, "residual ||C u - d|| : ", transformer->feasible   () ? "within tolerance" : std::to_string(transformer->report().residual_norm));
    logging::down();

    // Lagrange multipliers make the system indefinite
    const auto matrix_type = constraint_method == Method::Lagrange
        ? solver::DirectSolverMatrixType::General
        : solver::DirectSolverMatrixType::SPD;

    // Transformed and recovered solution
    DynamicVector q;
    DynamicVector T;

    // Final linearization, used for the equilibrium check including radiation
    SparseMatrix  check_matrix;
    DynamicVector check_rhs;

    if (radiation.empty()) {
        // Assemble and solve the linear constrained equilibrium
        auto A = Timer::measure(
            [&]() { return transformer->assemble_system_matrix(K); },
            "assembling constraint system matrix");

        auto b = Timer::measure(
            [&]() { return transformer->assemble_system_rhs(K, f); },
            "assembling constraint system RHS");

        // Reject nonfinite system coefficients before passing them to the solver
        logging::error(mattools::all_finite(A),
            "Matrix A contains NaN/Inf entries");
        logging::error(b.allFinite(),
            "b contains NaN/Inf entries");

        q = Timer::measure(
            [&]() { return A.rows() == 0 ? DynamicVector(DynamicVector::Zero(0)) : solve(device, method, A, b, matrix_type); },
            "solving constraint system");

        T = Timer::measure(
            [&]() { return transformer->recover_displacement(q); },
            "recovering full temperature vector T");

        check_matrix = std::move(K);
        check_rhs    = f;
    } else {
        /**
         * @brief Linearization of the radiative thermal balance at one temperature.
         *
         * Holds the untransformed Jacobian K + J_rad and right-hand side of the
         * affine problem for the next total temperature, its transformed
         * counterpart A, b, and whether all quadrature temperatures were
         * non-negative.
         */
        struct Linearization {
            SparseMatrix  jacobian;
            DynamicVector rhs;
            SparseMatrix  A;
            DynamicVector b;
            bool          physical = true;
        };

        // The residual R(T) = K T + g_rad(T) - f is linearized around T as the
        // affine problem for the next total temperature,
        //
        //     (K + J_rad) T_next = f - g_rad(T) + J_rad T.
        //
        // The common transformer therefore imposes nonzero prescribed
        // temperatures exactly once.
        const auto linearize = [&](const DynamicVector& temperature) {
            Linearization result;

            // Outward radiative heat flow and its tangent at the given temperature
            DynamicVector heat = DynamicVector::Zero(n_dofs);
            TripletList   triplets;
            for (const auto& [rad, scale] : radiation) {
                rad->assemble(*model->_data, dofs, temperature, heat, triplets, scale, result.physical);
            }

            SparseMatrix J(n_dofs, n_dofs);
            J.setFromTriplets(triplets.begin(), triplets.end());

            // Untransformed affine problem
            result.jacobian = K + J;
            result.jacobian.makeCompressed();
            result.rhs      = f - heat + J * temperature;

            // Constrained counterpart
            result.A = transformer->assemble_system_matrix(result.jacobian);
            result.b = transformer->assemble_system_rhs(result.jacobian, result.rhs);

            logging::error(mattools::all_finite(result.A),
                "RADIATION: Newton system matrix contains NaN/Inf entries");
            logging::error(result.b.allFinite(),
                "RADIATION: Newton right-hand side contains NaN/Inf entries");
            return result;
        };

        // Solve one transformed system without the solver's per-call report;
        // the iteration table below summarizes every solve
        const auto solve_quiet = [&](const SparseMatrix& A, const DynamicVector& b) -> DynamicVector {
            if (A.rows() == 0) return DynamicVector::Zero(0);

            SparseMatrix  matrix              = A;
            DynamicVector solution;
            const bool    logging_was_enabled = logging::is_enabled();
            logging::disable();
            try {
                solution = solve(device, method, matrix, b, matrix_type);
            } catch (...) {
                if (logging_was_enabled) logging::enable();
                throw;
            }
            if (logging_was_enabled) logging::enable();
            return solution;
        };

        // Iteration table in the layout of the nonlinear static analysis
        logging::info(true, "");
        logging::info(true, "Solver: ", solver::get_solver_name(device, method, matrix_type));
        logging::info(true, "Control: NEWTON (RADIATION)");
        logging::info(true, "");
        logging::info(true, " iter      rel_res         rel_dT   ls   asm_ms solve_ms");
        logging::info(true, "--------------------------------------------------------");

        // A positive initial linearization also anchors radiation-only models,
        // whose conductivity matrix would otherwise have a constant null mode
        Precision seed = Precision(300);
        for (const auto& [rad, scale] : radiation) {
            seed = std::max(seed, rad->ambient_temperature_);
        }

        auto current = linearize(DynamicVector::Constant(n_dofs, seed));
        q = solve_quiet(current.A, current.b);
        logging::error(q.allFinite(),
            "RADIATION: initial temperature iterate contains NaN/Inf entries");
        current = linearize(transformer->recover_displacement(q));

        // The linearized total-temperature system A q_next = b yields the
        // correction equation A dq = b - A q, including the Lagrange blocks.
        // The residual normalization stays constant across line-search trials.
        const Precision reference = std::max({
            current.b.norm(),
            (current.A * q).norm(),
            std::numeric_limits<Precision>::min()
        });

        // Common Newton kernel with line search in transformed coordinates
        tools::NewtonSolver newton;
        newton.maximum_iterations   = 100;
        newton.residual_tolerance   = std::max(Precision(1e-9), Precision(100) * std::numeric_limits<Precision>::epsilon());
        newton.correction_tolerance = std::max(Precision(1e-6), Precision(100) * std::numeric_limits<Precision>::epsilon());

        const bool converged = newton.solve(
            q,
            // Residual and tangent of the transformed affine problem
            [&](const DynamicVector& state, DynamicVector& residual, SparseMatrix& tangent) {
                auto trial = linearize(transformer->recover_displacement(state));
                residual = trial.b - trial.A * state;
                tangent  = std::move(trial.A);
            },
            // Linear solve of one correction
            [&](const SparseMatrix& tangent, const DynamicVector& residual) {
                return solve_quiet(tangent, residual);
            },
            // Residual norm relative to the initial linearization
            [&](const DynamicVector& residual) {
                return residual.norm() / reference;
            },
            // Relative temperature correction; Lagrange multipliers have other
            // physical units and must not enter this norm.
            [&](const DynamicVector& state, const DynamicVector& correction) {
                const DynamicVector dT          = transformer->recover_increment(correction);
                const DynamicVector temperature = transformer->recover_displacement(state);
                return dT.norm() / std::max(Precision(1), temperature.norm());
            },
            // One table row per iteration
            [&](Index     iteration,
                Precision residual,
                Precision correction,
                Index     line_search_iterations,
                Time      assembly_ms,
                Time      solve_ms) {
                logging::info(
                    true,
                    std::setw(5), iteration,
                    std::scientific, std::setprecision(3),
                    std::setw(13), residual,
                    std::setw(15), correction,
                    std::setw(5), line_search_iterations,
                    std::fixed, std::setprecision(1),
                    std::setw(9), assembly_ms,
                    std::setw(9), solve_ms
                );
            }
        );
        logging::info(true, "");
        logging::error(converged,
            "RADIATION: stationary Newton solve failed: ", newton.failure_reason());

        // Recover and validate the converged absolute temperatures
        T = Timer::measure(
            [&]() { return transformer->recover_displacement(q); },
            "recovering full temperature vector T");
        current = linearize(T);

        logging::error(T.allFinite(),
            "RADIATION: converged temperature contains NaN/Inf entries");
        logging::error(current.physical && T.minCoeff() >= Precision(0),
            "RADIATION: converged temperature must be non-negative Kelvin");

        check_matrix = std::move(current.jacobian);
        check_rhs    = std::move(current.rhs);
    }

    model::Field temperature = dofs.expand(T);
    temperature.name = "TEMPERATURE";

    // Unconnected and non-thermal nodes are not part of the solved system.
    // Preserve their step-start temperature so the committed field remains
    // a complete state for subsequent thermal or structural analyses.
    // A missing start value is not a physical zero and must not be invented.
    const auto& start_temperature = model->_data->temperature_target;
    for (Index node = 0; node < temperature.rows; ++node) {
        if (dofs(node, 0) >= 0) continue;

        logging::error(start_temperature != nullptr
                    && node < start_temperature->rows
                    && start_temperature->components == 1
                    && std::isfinite((*start_temperature)(node, 0)),
            "STEADYHEATTRANSFER: no finite start temperature for inactive thermal node ", node);
        temperature(node, 0) = (*start_temperature)(node, 0);
    }

    // Publish the total temperature for output and subsequent structural steps
    model->_data->temperature_target = std::make_shared<model::Field>(std::move(temperature));

    // HFL is recovered on demand from the newly solved absolute temperature
    using io::writer::OutputField;
    writer->add_loadcase(id, io::writer::WriterStepType::Static);
    output.begin_frame();
    output.provide(OutputField::TEMPERATURE, *model->_data->temperature_target);
    output.write_frame(*writer, model->_data.get());

    transformer->post_check_static(check_matrix, check_rhs, q);
    model->step_end();
}

} // namespace fem::loadcase
