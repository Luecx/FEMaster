/**
 * @file condition_history.cpp
 * @brief Implements the step-wise history of active condition definitions.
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
 * The initial state is frozen to the last committed target. The first step
 * therefore starts from an empty state. The editable target keeps all
 * root-level edits made since then, but omits the collector selections of the
 * previous step: collectors are selected per step and must be selected again.
 * Their contributions remain in the initial state so they can ramp down.
 *
 * Target and identifiers are saved so that discard() can restore them.
 */
void ConditionHistory::begin() {
    logging::error(!in_step_,
        "ConditionHistory: nested steps are not supported");

    // Save the pre-step target for a later discard
    rollback_target_      = target_;
    rollback_identifiers_ = identifiers_;

    // Freeze the start state and deselect the previous collector contributions
    initial_ = committed_;
    for (const auto& [family, condition] : committed_selected_) {
        target_.remove(family, condition);
    }

    // Start with an empty collector selection
    selected_ .clear();
    activated_.clear();
    in_step_ = true;
}

/**
 * @brief Inserts the selected collector definitions into the step target.
 *
 * Called once all step keywords are processed and before the analysis reads
 * the target. Only pointers that were not already active are recorded as
 * activated, so a collector definition that also exists as a direct condition
 * is never deselected in the next step.
 */
void ConditionHistory::finalize() {
    logging::error(in_step_,
        "ConditionHistory: finalize requires an active step");

    // Remember only newly inserted selections
    for (const auto& selection : selected_) {
        if (target_.add(selection.first, selection.second)) activated_.push_back(selection);
    }
}

/**
 * @brief Accepts the step target after a successful analysis.
 *
 * The target becomes the committed state and thereby the initial state of the
 * next step. All identified definitions are now inherited, so a later OP=NEW
 * removes them.
 */
void ConditionHistory::commit() {
    logging::error(in_step_,
        "ConditionHistory: commit requires an active step");

    // The successful target starts the next step
    committed_          = target_;
    committed_selected_ = std::move(activated_);

    // Every definition of this step is inherited by the next one
    for (auto& index : identifiers_) {
        for (auto& [identifier, entries] : index) {
            for (auto& entry : entries) entry.second = true;
        }
    }

    // Release the step-local state
    rollback_target_      = ConditionState{};
    rollback_identifiers_ = {};
    selected_ .clear();
    activated_.clear();
    in_step_ = false;
}

/**
 * @brief Drops all edits of the current step.
 *
 * Used for perturbation steps, which are trial evaluations only. Target and
 * identifiers return to their state before begin(); the committed state and
 * the previous collector selections stay untouched.
 */
void ConditionHistory::discard() {
    logging::error(in_step_,
        "ConditionHistory: discard requires an active step");

    // Restore the pre-step target
    target_      = std::move(rollback_target_);
    identifiers_ = std::move(rollback_identifiers_);

    // Release the step-local state
    rollback_target_      = ConditionState{};
    rollback_identifiers_ = {};
    selected_ .clear();
    activated_.clear();
    in_step_ = false;
}

/**
 * @brief Clears the complete history for an independent input deck.
 */
void ConditionHistory::reset() {
    *this = ConditionHistory{};
}

/**
 * @brief Inserts one definition into the target and indexes its input identifier.
 *
 * Several definitions may share an identifier, because one input row can be
 * split into several fragments, e.g. by nodal TRANSFORM bases. Inserting the
 * same pointer twice changes neither the target nor the index.
 *
 * @param family     Condition family receiving the definition.
 * @param condition  Non-null shared physical definition.
 * @param identifier Original input target, e.g. "NSET:LEFT"; may be empty.
 */
void ConditionHistory::add(ConditionFamily    family,
                           Condition::Ptr     condition,
                           const std::string& identifier) {
    logging::error(condition != nullptr,
        "ConditionHistory: cannot add a null condition");

    // Definitions added outside a step are already inherited by the next step
    if (!target_.add(family, condition)) return;
    identifiers_[family][identifier].emplace_back(std::move(condition), !in_step_);
}

/**
 * @brief Replaces all definitions of an identifier that share a target (OP=MOD).
 *
 * Every definition indexed under the identifier is compared with every
 * replacement through Condition::same_target. Matching definitions are removed
 * from the target only; the initial state keeps them for the ramp-down.
 * Non-matching definitions stay active, so a changed DOF mask or a changed
 * region keeps both contributions. All replacements are then added.
 *
 * The row is handled atomically, so an earlier fragment never replaces a later
 * fragment of the same row.
 *
 * @param family       Condition family of the replacements.
 * @param identifier   Original input target selecting the candidates.
 * @param replacements Non-null definitions of one input row.
 */
void ConditionHistory::modify(ConditionFamily             family,
                              const std::string&          identifier,
                              std::vector<Condition::Ptr> replacements) {
    for (const auto& condition : replacements) {
        logging::error(condition != nullptr,
            "ConditionHistory: cannot modify with a null condition");
    }
    if (replacements.empty()) return;

    // Remove all indexed definitions that one of the replacements targets
    auto& index = identifiers_[family];
    const auto found = index.find(identifier);
    if (found != index.end()) {
        const bool identified = !identifier.empty();

        auto& entries = found->second;
        entries.erase(std::remove_if(entries.begin(), entries.end(), [&](const Entry& entry) {
            const bool matched = std::any_of(replacements.begin(), replacements.end(), [&](const auto& incoming) {
                return entry.first->same_target(*incoming, identified);
            });
            if (matched) target_.remove(family, entry.first);
            return matched;
        }), entries.end());
        if (entries.empty()) index.erase(found);
    }

    // Insert the complete row
    for (auto& condition : replacements) {
        add(family, std::move(condition), identifier);
    }
}

/**
 * @brief Removes all inherited definitions of one family from the target (OP=NEW).
 *
 * Definitions introduced earlier in the current step stay active. Outside a
 * step every definition is inherited, so the family is cleared completely.
 * Removed definitions remain in the initial state and ramp down.
 *
 * @param family Condition family to clear.
 */
void ConditionHistory::clear(ConditionFamily family) {
    auto& index = identifiers_[family];
    for (auto it = index.begin(); it != index.end();) {
        // Drop inherited entries from target and index
        auto& entries = it->second;
        entries.erase(std::remove_if(entries.begin(), entries.end(), [&](const Entry& entry) {
            if (entry.second) target_.remove(family, entry.first);
            return entry.second;
        }), entries.end());

        // Erase identifiers without remaining definitions
        it = entries.empty() ? index.erase(it) : std::next(it);
    }
}

/**
 * @brief Selects a reusable collector definition for the current step.
 *
 * The selection takes effect in finalize(). Selecting the same pointer for
 * the same family again has no effect.
 *
 * @param family    Condition family in which the definition participates.
 * @param condition Non-null reusable definition of a named collector.
 */
void ConditionHistory::select(ConditionFamily family, Condition::Ptr condition) {
    logging::error(condition != nullptr,
        "ConditionHistory: cannot select a null condition");

    // Deduplicate (family, pointer) pairs
    Selection selection{family, std::move(condition)};
    if (std::find(selected_.begin(), selected_.end(), selection) == selected_.end()) {
        selected_.push_back(std::move(selection));
    }
}

} // namespace fem::bc
