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

/**
 * @brief Starts a new step from the last committed state.
 *
 * The initial state is frozen to the last committed target, so the first step
 * starts from an empty state. Root-level changes since then remain in the
 * editable sources but not in the initial state. Collector selections of the
 * previous step stay initial-only and must be selected again.
 *
 * The sources are saved so that discard() can restore them.
 */
void ConditionHistory::begin() {
    logging::error(!in_step_,
        "ConditionHistory: nested steps are not supported");

    // Save the sources and freeze the start state
    rollback_sources_ = sources_;
    initial_          = committed_;

    // Start with an empty, not yet finalized collector selection
    selected_.clear();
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
 * next step. Collector selections that were newly activated in this step stay
 * visible between steps. All sources are now inherited, so a later OP=NEW
 * removes them.
 */
void ConditionHistory::commit() {
    logging::error(in_step_,
        "ConditionHistory: commit requires an active step");

    // The successful target starts the next step
    committed_          = target();
    committed_selected_ = std::move(activated_);

    // Every remaining source is inherited by the next step
    for (auto& family : sources_) {
        for (auto& [source, definition] : family) definition.inherited = true;
    }

    // Release the step-local state
    rollback_sources_ = {};
    selected_.clear();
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

    // Restore the root-level sources from before begin()
    sources_          = std::move(rollback_sources_);
    rollback_sources_ = {};

    // Release the step-local state
    selected_.clear();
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

    // Replace the complete source including all of its physical fragments
    sources_[family].insert_or_assign(source, Definition{
        std::move(replacements), !in_step_
    });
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
    // Erase inherited sources only
    auto& sources = sources_[family];
    for (auto it = sources.begin(); it != sources.end();) {
        it = it->second.inherited ? sources.erase(it) : std::next(it);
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

    // Deduplicate (family, pointer) pairs; a finalized target must be rebuilt
    Selection selection{family, std::move(condition)};
    if (std::find(selected_.begin(), selected_.end(), selection) == selected_.end()) {
        selected_.push_back(std::move(selection));
        if (in_step_ && finalized_) target_dirty_ = true;
    }
}

/**
 * @brief Returns the current target, rebuilding it if any edit happened.
 *
 * The target is the union of all source fragments and the applicable
 * collector selections. Between steps these are the selections of the last
 * committed step; inside a step only the finalized selections of this step.
 * Selections that are inserted here for the first time inside a step are
 * recorded as activated for commit().
 *
 * @return Physical target state of the current step or of the next step.
 */
const ConditionState& ConditionHistory::target() const {
    if (!target_dirty_) return target_;

    // Flatten all source fragments into the target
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
