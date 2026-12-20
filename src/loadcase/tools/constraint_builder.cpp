/**
 * @file constraint_builder.cpp
 * @brief Implements the shared construction of constraint transformers.
 *
 * @see constraint_builder.h
 *
 * @author Finn Eggers
 * @date 20.12.2026
 */

#include "constraint_builder.h"

#include "../../core/logging.h"
#include "../../core/timer.h"

#include <cmath>
#include <string>
#include <utility>

namespace fem::loadcase::tools {

/**
 * @brief Stores the DOF map and takes ownership of the flattened equations.
 *
 * @param dofs      Active DOF map the equations refer to.
 * @param equations Flattened constraint equations of the analysis.
 */
ConstraintBuilder::ConstraintBuilder(const model::SystemDofs& dofs, constraint::Equations equations)
    : dofs_     (dofs),
      equations_(std::move(equations)) {}

/**
 * @brief Expresses the equations relative to a carried-over total displacement.
 *
 * Each equation C u = d is rewritten in terms of the increment u - u_0:
 *
 *     C (u - u_0) = d - C u_0.
 *
 * An already satisfied equation would leave a roundoff residual of the order
 * of the cancelled terms. Such residuals are set to zero relative to the scale
 *
 *     |d| + sum_i |c_i u_0,i|,
 *
 * so the incremental constraint stays homogeneous and Riks or perturbation
 * steps are not driven by numerical noise.
 *
 * @param base Total nodal displacement u_0 the increment is measured from.
 */
void ConstraintBuilder::offset(const model::Field& base) {
    // Relative tolerance below which a shifted right-hand side counts as zero
    const Precision tolerance = constraint::NullSpaceOptions{}.feasibility_tolerance;

    for (auto& equation : equations_) {
        // Subtract C u_0 term by term and accumulate the magnitude of the cancellation
        Precision scale = std::abs(equation.rhs);
        for (const auto& entry : equation.entries) {
            const Precision term = entry.coeff * base(entry.node_id, entry.dof);
            equation.rhs        -= term;
            scale               += std::abs(term);
        }

        // Suppress roundoff from an equation that u_0 already satisfies
        if (std::abs(equation.rhs) <= tolerance * scale) equation.rhs = Precision(0);
    }
}

/**
 * @brief Constructs the constraint transformer and logs its summary.
 *
 * The transformer maps between the n active DOFs and the solver unknowns
 * according to the selected method (elimination, null space or Lagrange).
 * The summary reports the dimensions m x n of C, its rank when known, the
 * number of solver unknowns and whether the constraint system is homogeneous
 * and feasible. The residual ||C u_p - d|| is printed only for infeasible
 * systems.
 *
 * @param n_dofs  Number of active DOFs, i.e. the size of the assembled system.
 * @param options Transformer options including the enforcement method.
 *
 * @return Newly constructed constraint transformer.
 */
std::unique_ptr<ConstraintBuilder::Transformer> ConstraintBuilder::build(Index n_dofs, const Transformer::Options& options) const {
    // Build the transformer from the stored equations
    auto transformer = Timer::measure(
        [&]() { return std::make_unique<Transformer>(equations_, dofs_, n_dofs, options); },
        "building constraint transformer");

    // Report the dimensions and properties of C u = d
    const auto& report = transformer->report();
    const auto  rank   = transformer->rank_known() ? std::to_string(transformer->rank()) : std::string("not computed");
    const auto  resid  = transformer->feasible  () ? std::string("within tolerance")     : std::to_string(report.residual_norm);

    logging::info(true, "");
    logging::info(true, "Constraint summary");
    logging::up();
    logging::info(true, "m (rows of C)        : ", report.equations);
    logging::info(true, "n (cols of C)        : ", report.dofs);
    logging::info(true, "rank(C)              : ", rank);
    logging::info(true, "method               : ", transformer->method_name());
    logging::info(true, "solver unknowns      : ", transformer->unknowns());
    logging::info(true, "homogeneous          : ", transformer->homogeneous() ? "true" : "false");
    logging::info(true, "feasible             : ", transformer->feasible   () ? "true" : "false");
    logging::info(true, "residual ||C u - d|| : ", resid);
    logging::down();

    return transformer;
}

} // namespace fem::loadcase::tools
