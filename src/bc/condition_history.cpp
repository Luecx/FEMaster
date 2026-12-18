/**
 * @file condition_history.cpp
 * @brief Implements the step-wise history of logical condition definitions.
 *
 * @see condition_history.h
 *
 * @author Finn Eggers
 * @date 18.12.2026
 */

#include "condition_history.h"

#include "../core/logging.h"

#include <algorithm>
#include <iterator>

namespace fem::bc {

void ConditionHistory::begin() {
    logging::error(!in_step_,
        "ConditionHistory: nested steps are not supported");

    // Root-level changes are included in the editable sources but not in the
    // frozen initial state. Previous collectors remain initial-only this step.
    rollback_sources_ = sources_;
    initial_ = committed_;
    selected_.clear();
    in_step_ = true;
    finalized_ = false;
    target_dirty_ = true;
}

void ConditionHistory::finalize() {
    logging::error(in_step_,
        "ConditionHistory: finalize requires an active step");

    // Collector selections become visible alongside the direct sources.
    finalized_ = true;
    target_dirty_ = true;
}

void ConditionHistory::commit() {
    logging::error(in_step_,
        "ConditionHistory: commit requires an active step");

    committed_ = target();
    committed_selected_ = std::move(activated_);

    // Every remaining source is inherited by the next step.
    for (auto& family : sources_) {
        for (auto& [source, definition] : family) definition.inherited = true;
    }

    rollback_sources_ = {};
    selected_.clear();
    in_step_ = false;
    finalized_ = false;
    target_dirty_ = true;
}

void ConditionHistory::discard() {
    logging::error(in_step_,
        "ConditionHistory: discard requires an active step");

    // Trial edits have no effect on the last committed physical state or its
    // collector selections. Restore the root-level sources from before begin.
    sources_ = std::move(rollback_sources_);
    rollback_sources_ = {};
    selected_.clear();
    in_step_ = false;
    finalized_ = false;
    target_dirty_ = true;
}

void ConditionHistory::reset() {
    *this = ConditionHistory{};
}

void ConditionHistory::modify(ConditionFamily family, const std::string& source,
                              Conditions replacements) {
    if (replacements.empty()) return;
    logging::error(!source.empty(),
        "ConditionHistory: a direct definition requires a source");
    for (const auto& condition : replacements) {
        logging::error(condition != nullptr,
            "ConditionHistory: cannot modify with a null condition");
    }

    // Replace the complete source including all of its physical fragments.
    // The initial state retains its shared pointers for unloading.
    sources_[family].insert_or_assign(source, Definition{
        std::move(replacements), !in_step_
    });
    target_dirty_ = true;
}

void ConditionHistory::clear(ConditionFamily family) {
    auto& sources = sources_[family];
    for (auto it = sources.begin(); it != sources.end();) {
        it = it->second.inherited ? sources.erase(it) : std::next(it);
    }
    target_dirty_ = true;
}

void ConditionHistory::select(ConditionFamily family, Condition::Ptr condition) {
    logging::error(condition != nullptr,
        "ConditionHistory: cannot select a null condition");

    Selection selection{family, std::move(condition)};
    if (std::find(selected_.begin(), selected_.end(), selection) == selected_.end()) {
        selected_.push_back(std::move(selection));
        if (in_step_ && finalized_) target_dirty_ = true;
    }
}

const ConditionState& ConditionHistory::target() const {
    if (!target_dirty_) return target_;

    target_ = ConditionState{};
    activated_.clear();
    for (Index family = 0; family < N_CONDITION_FAMILIES; ++family) {
        for (const auto& [source, definition] : sources_[family]) {
            for (const auto& condition : definition.conditions) {
                target_.add(static_cast<ConditionFamily>(family), condition);
            }
        }
    }

    // Between steps the accepted selections remain visible. Within a step,
    // only explicitly finalized selections participate in the target.
    if (!in_step_ || finalized_) {
        const auto& selections = in_step_ ? selected_ : committed_selected_;
        for (const auto& [family, condition] : selections) {
            // A selection already present as a direct source must not
            // acquire a second, independent lifetime.
            if (target_.add(family, condition) && in_step_) {
                activated_.emplace_back(family, condition);
            }
        }
    }

    target_dirty_ = false;
    return target_;
}

} // namespace fem::bc
