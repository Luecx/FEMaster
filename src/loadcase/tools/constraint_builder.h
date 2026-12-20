/**
 * @file constraint_builder.h
 * @brief Declares the shared construction of constraint transformers for load cases.
 *
 * Every load case converts its collected constraint equations
 *
 *     C u = d
 *
 * into a `ConstraintTransformer` and logs the same diagnostic summary. Analyses
 * that continue from a carried-over displacement u_0 additionally express the
 * constraints incrementally:
 *
 *     C (u - u_0) = d - C u_0.
 *
 * DOF numbering, equation collection and matrix assembly remain the load
 * case's responsibility, since they differ between structural and thermal
 * analyses and may involve temporary constraints such as inertia relief.
 *
 * @see constraint::ConstraintTransformer
 *
 * @author Finn Eggers
 * @date 20.12.2026
 */

#pragma once

#include "../../constraints/transformer/constraint_transformer.h"
#include "../../data/field.h"
#include "../../model/system_dofs.h"

#include <memory>

namespace fem::loadcase::tools {

/**
 * @brief Builds a constraint transformer from collected equations.
 *
 * The builder owns a copy of the flattened equations, so offsetting their
 * right-hand side never touches the source constraint groups used for
 * reporting and reaction recovery. The DOF map is referenced and must outlive
 * the builder.
 */
class ConstraintBuilder {
public:
    using Transformer = constraint::ConstraintTransformer;

    // Construction
    ConstraintBuilder(const model::SystemDofs& dofs, constraint::Equations equations);

    // Express the equations relative to a carried-over total displacement
    void offset(const model::Field& base);

    // Construct the transformer and log its constraint summary
    std::unique_ptr<Transformer> build(Index n_dofs, const Transformer::Options& options) const;
    std::unique_ptr<Transformer> build(Index n_dofs, Transformer::Method method) const { return build(n_dofs, Transformer::Options{method}); }

private:
    // Active DOF map and the equations passed to the transformer
    const model::SystemDofs& dofs_;
    constraint::Equations    equations_;
};

} // namespace fem::loadcase::tools
