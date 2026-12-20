/**
 * @file constraint_context.h
 * @brief Step-local preparation of structural or thermal constraint systems.
 */

#pragma once

#include "../../bc/condition_state.h"
#include "../../constraints/constraint_groups.h"
#include "../../constraints/transformer/constraint_transformer.h"
#include "../../model/system_dofs.h"

#include <memory>

namespace fem::model {
struct Model;
struct Field;
}

namespace fem::loadcase::tools {

/**
 * Numbers active DOFs, collects equations, and constructs the requested
 * ConstraintTransformer. Collection is explicit because analyses may add
 * temporary constraints (e.g. inertia relief) before collecting.
 *
 * The source groups remain absolute and available for reaction recovery.
 * offset_rhs() changes only the flattened equations used by the transformer.
 * Matrix assembly and numerical solution remain the load case's responsibility.
 */
class ConstraintContext {
public:
    enum class Domain { Structural, Thermal };
    using Transformer = constraint::ConstraintTransformer;

    ConstraintContext(model::Model& model,
                      const bc::ConditionState& target,
                      bool report_groups = false,
                      Domain domain = Domain::Structural);

    model::SystemDofs& dofs() { return dofs_; }
    const model::SystemDofs& dofs() const { return dofs_; }

    void collect();
    const constraint::ConstraintGroups& groups() const;
    void offset_rhs(const model::Field& base);

    std::unique_ptr<Transformer> build(Index n_dofs, Transformer::Method method) const;
    std::unique_ptr<Transformer> build(Index n_dofs, const Transformer::Options& options) const;

private:
    model::Model& model_;
    const bc::ConditionState& target_;
    bool report_groups_;
    Domain domain_;

    model::SystemDofs dofs_;
    constraint::ConstraintGroups groups_;
    constraint::Equations equations_;
    bool collected_ = false;
};

} // namespace fem::loadcase::tools
