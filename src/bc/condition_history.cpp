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

namespace fem::bc {

/**
 * @brief Starts a new step from the last committed state.
 *
 * The initial state is frozen to the last committed target, so the first step
 * starts from an empty state. Root-level changes since then remain in the
 * editable sources but not in the initial state. Collector selections of the
 * previous step stay initial-only and must be selected again.
 *
 * The source maps are unchanged; stopped and started are empty between steps.
 */
void ConditionHistory::begin() {
    logging::error(!in_step_,
        "ConditionHistory: nested steps are not supported");

    // Freeze the start state without copying any logical sources
    initial_ = committed_;

    // Start with an empty, not yet finalized collector selection
    selected_     = {};
    in_step_      = true;
    finalized_    = false;
    target_dirty_ = true;
}

/**
 * @brief Makes the selected collector conditions part of the step target.
 *
 * Called once all step keywords are processed and before the analysis reads
 * the target. The next target() call inserts the selections next to the
 * direct sources.
 */
void ConditionHistory::finalize() {
    logging::error(in_step_,
        "ConditionHistory: finalize requires an active step");

    // Collector selections become visible alongside the direct sources
    finalized_    = true;
    target_dirty_ = true;
}

/**
 * @brief Accepts the step target after a successful analysis.
 *
 * The target becomes the committed state and thereby the initial state of the
 * next step. Conditions contributed only by selections stay visible between
 * steps. All surviving sources become continued, so a later OP=NEW removes
 * them.
 */
void ConditionHistory::commit() {
    logging::error(in_step_,
        "ConditionHistory: commit requires an active step");

    // The successful target starts the next step.
    committed_ = target();

    // All surviving sources become continued in the next step.
    for (Index family = 0; family < N_CONDITION_FAMILIES; ++family) {
        continued_sources_[family].merge(started_sources_[family]);
        stopped_sources_[family].clear();
    }

    // Only conditions contributed exclusively by selections remain visible
    // between steps. A direct source must not acquire a second lifetime.
    committed_selected_ = finalized_ ? std::move(selected_) : ConditionState{};
    for (Index family = 0; family < N_CONDITION_FAMILIES; ++family) {
        const auto condition_family = static_cast<ConditionFamily>(family);
        if (committed_selected_.get(condition_family).empty()) continue;
        for (const auto& [source, conditions] : continued_sources_[family]) {
            for (const auto& condition : conditions) {
                committed_selected_.remove(condition_family, condition);
            }
        }
    }

    selected_     = {};
    in_step_      = false;
    finalized_    = false;
    target_dirty_ = true;
}

/**
 * @brief Drops all edits of the current step.
 *
 * Used for perturbation steps, which are trial evaluations only. The sources
 * return to their state before begin(); the last committed state and its
 * collector selections stay untouched.
 */
void ConditionHistory::discard() {
    logging::error(in_step_,
        "ConditionHistory: discard requires an active step");

    // Restore the original sources and discard the step-local replacements.
    for (Index family = 0; family < N_CONDITION_FAMILIES; ++family) {
        continued_sources_[family].merge(stopped_sources_[family]);
        started_sources_[family].clear();
    }

    selected_     = {};
    in_step_      = false;
    finalized_    = false;
    target_dirty_ = true;
}

/**
 * @brief Clears the complete history for an independent input deck.
 */
void ConditionHistory::reset() {
    *this = ConditionHistory{};
}

/**
 * @brief Replaces a complete logical source (OP=MOD).
 *
 * All physical fragments of the source are replaced at once, so an earlier
 * fragment never survives next to the new definition. The initial state keeps
 * the old shared pointers, so their contribution can ramp down during the step.
 * A source modified inside a step is no longer inherited and survives a later
 * OP=NEW of the same step.
 *
 * @param family       Condition family of the source.
 * @param source       Nonempty logical source key, e.g. "NSET:LEFT:DOF:1".
 * @param replacements Non-null physical fragments; an empty vector is ignored.
 */
void ConditionHistory::modify(ConditionFamily    family,
                              const std::string& source,
                              Conditions         replacements) {
    if (replacements.empty()) return;

    // Validate the source key and all fragments
    logging::error(!source.empty(),
        "ConditionHistory: a direct definition requires a source");
    for (const auto& condition : replacements) {
        logging::error(condition != nullptr,
            "ConditionHistory: cannot modify with a null condition");
    }

    if (in_step_) {
        // Preserve the original source for rollback, if it has not already
        // been stopped. Further modifications replace only the started entry.
        auto original = continued_sources_[family].extract(source);
        if (!original.empty()) {
            stopped_sources_[family].insert(std::move(original));
        }
        started_sources_[family].insert_or_assign(source, std::move(replacements));
    } else {
        continued_sources_[family].insert_or_assign(source, std::move(replacements));
    }
    target_dirty_ = true;
}

/**
 * @brief Removes all inherited sources of one family (OP=NEW).
 *
 * Sources defined earlier in the current step stay active. Outside a step
 * every source is inherited, so the family is cleared completely. Removed
 * definitions remain in the initial state and ramp down.
 *
 * @param family Condition family to clear.
 */
void ConditionHistory::clear(ConditionFamily family) {
    if (in_step_) {
        stopped_sources_[family].merge(continued_sources_[family]);
    } else {
        continued_sources_[family].clear();
    }
    target_dirty_ = true;
}

/**
 * @brief Selects a reusable collector condition for the current step.
 *
 * The selection takes effect once the step is finalized. Selecting the same
 * pointer for the same family again has no effect.
 *
 * @param family    Condition family in which the condition participates.
 * @param condition Non-null reusable condition of a named collector.
 */
void ConditionHistory::select(ConditionFamily family, Condition::Ptr condition) {
    logging::error(condition != nullptr,
        "ConditionHistory: cannot select a null condition");

    // ConditionState deduplicates pointers within each family.
    if (selected_.add(family, std::move(condition)) && in_step_ && finalized_) {
        target_dirty_ = true;
    }
}

/**
 * @brief Returns the current target, rebuilding it if any edit happened.
 *
 * The target is the union of all source fragments and the applicable
 * collector selections. Between steps these are the selections of the last
 * committed step; inside a step only the finalized selections of this step.
 * Selection-only conditions are determined at commit(), not cached here.
 *
 * @return Physical target state of the current step or of the next step.
 */
const ConditionState& ConditionHistory::target() const {
    if (!target_dirty_) return target_;

    // Only continued and started sources participate in the target.
    target_ = ConditionState{};
    for (Index family = 0; family < N_CONDITION_FAMILIES; ++family) {
        const auto condition_family = static_cast<ConditionFamily>(family);
        for (const auto* sources : {&continued_sources_, &started_sources_}) {
            for (const auto& [source, conditions] : (*sources)[family]) {
                for (const auto& condition : conditions) {
                    target_.add(condition_family, condition);
                }
            }
        }

        // Between steps the accepted selections remain visible. Within a step,
        // only explicitly finalized selections participate in the target.
        if (!in_step_ || finalized_) {
            const auto& selections = in_step_ ? selected_ : committed_selected_;
            for (const auto& condition : selections.get(condition_family)) {
                target_.add(condition_family, condition);
            }
        }
    }

    target_dirty_ = false;
    return target_;
}

} // namespace fem::bc
