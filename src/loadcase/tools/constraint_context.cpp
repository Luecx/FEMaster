/**
 * @file constraint_context.cpp
 * @brief Implements common constraint preparation and diagnostics.
 */

#include "constraint_context.h"

#include "../../core/logging.h"
#include "../../core/timer.h"
#include "../../model/model.h"

#include <cmath>

namespace fem::loadcase::tools {

ConstraintContext::ConstraintContext(model::Model& model,
                                     const bc::ConditionState& target,
                                     bool report_groups,
                                     Domain domain)
    : model_(model), target_(target), report_groups_(report_groups), domain_(domain),
      dofs_(Timer::measure(
          [&]() {
              return domain == Domain::Structural
                  ? model.build_structural_dofs()
                  : model.build_thermal_dofs();
          },
          domain == Domain::Structural
              ? "numbering structural degrees of freedom"
              : "numbering thermal degrees of freedom")) {}

void ConstraintContext::collect() {
    logging::error(!collected_, "ConstraintContext: equations already collected");

    groups_ = Timer::measure(
        [&]() {
            if (domain_ == Domain::Structural) {
                return model_.collect_constraints(dofs_, target_);
            }
            constraint::ConstraintGroups groups;
            groups.supports = model_.collect_thermal_constraints(target_);
            return groups;
        },
        domain_ == Domain::Structural
            ? "building constraints"
            : "collecting prescribed temperatures");

    if (report_groups_) groups_.report();
    equations_ = groups_.flatten();
    collected_ = true;
}

const constraint::ConstraintGroups& ConstraintContext::groups() const {
    logging::error(collected_, "ConstraintContext: collect equations first");
    return groups_;
}

void ConstraintContext::offset_rhs(const model::Field& base) {
    logging::error(collected_, "ConstraintContext: collect equations first");

    // C (u - u_base) = d - C u_base. Suppress roundoff from an already
    // satisfied equation so its incremental constraint remains homogeneous.
    const Precision tolerance = constraint::NullSpaceOptions{}.feasibility_tolerance;
    for (auto& equation : equations_) {
        Precision scale = std::abs(equation.rhs);
        for (const auto& entry : equation.entries) {
            const Precision term = entry.coeff * base(entry.node_id, entry.dof);
            equation.rhs -= term;
            scale += std::abs(term);
        }
        if (std::abs(equation.rhs) <= tolerance * scale) equation.rhs = Precision(0);
    }
}

std::unique_ptr<ConstraintContext::Transformer>
ConstraintContext::build(Index n_dofs, Transformer::Method method) const {
    Transformer::Options options;
    options.method = method;
    return build(n_dofs, options);
}

std::unique_ptr<ConstraintContext::Transformer>
ConstraintContext::build(Index n_dofs, const Transformer::Options& options) const {
    logging::error(collected_, "ConstraintContext: collect equations first");

    auto transformer = Timer::measure(
        [&]() {
            return std::make_unique<Transformer>(equations_, dofs_, n_dofs, options);
        },
        "building constraint transformer");

    logging::info(true, "");
    logging::info(true, "Constraint summary");
    logging::up();
    logging::info(true, "m (rows of C)        : ", transformer->report().equations);
    logging::info(true, "n (cols of C)        : ", transformer->report().dofs);
    logging::info(true, "rank(C)              : ", transformer->rank_known() ? std::to_string(transformer->rank()) : "not computed");
    logging::info(true, "method               : ", transformer->method_name());
    logging::info(true, "solver unknowns      : ", transformer->unknowns());
    logging::info(true, "homogeneous          : ", transformer->homogeneous() ? "true" : "false");
    logging::info(true, "feasible             : ", transformer->feasible() ? "true" : "false");
    logging::info(true, "residual ||C u - d|| : ", transformer->feasible() ? "within tolerance" : std::to_string(transformer->report().residual_norm));
    logging::down();

    return transformer;
}

} // namespace fem::loadcase::tools
