/**
 * @file condition_history.h
 * @brief Defines the step-wise history of active condition definitions.
 *
 * A ConditionHistory owns everything that decides which physical conditions
 * are active in which step: the frozen initial state, the editable target
 * state, the last committed target, the original input identifiers used by
 * OP=MOD/NEW and the per-step collector selections.
 *
 * Outside a step, edits change the target that the next step starts from.
 * Inside a step, edits change only the step target. A successful step commits
 * its target as the initial state of the following step; a perturbation step
 * is discarded and leaves the history unchanged.
 *
 * The history knows neither load cases nor input syntax. Readers translate
 * keywords into add/modify/clear/select calls, and analyses read the initial
 * and target states.
 *
 * @see ConditionState
 * @see Condition
 *
 * @author Finn Eggers
 * @date 18.12.2026
 */

#pragma once

#include "condition_state.h"

#include <array>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace fem::bc {

/**
 * @brief Initial, target and committed condition states with input identities.
 *
 * Definitions are shared pointers and never mutated. Replacing a definition
 * removes the old pointer from the target only, so the frozen initial state
 * still contains it and its contribution can ramp down during the step.
 */
struct ConditionHistory {
    // Identified definition and whether it existed before the current step
    using Entry       = std::pair<Condition::Ptr, bool>;
    using Identifiers = std::unordered_map<std::string, std::vector<Entry>>;
    using Selection   = std::pair<ConditionFamily, Condition::Ptr>;

private:
    // Frozen start state of the current step and last successfully committed target
    ConditionState initial_;
    ConditionState committed_;

    // Editable target: the step target inside a step, otherwise the next start target
    ConditionState target_;
    ConditionState rollback_target_;

    // Original input identifiers of every directly defined target condition
    std::array<Identifiers, N_CONDITION_FAMILIES> identifiers_;
    std::array<Identifiers, N_CONDITION_FAMILIES> rollback_identifiers_;

    // Collector selections of the current step, those newly inserted by
    // finalize() and those of the last committed step
    std::vector<Selection> selected_;
    std::vector<Selection> activated_;
    std::vector<Selection> committed_selected_;

    // True between begin() and commit() or discard()
    bool in_step_ = false;

public:
    // Step lifecycle
    void begin   ();
    void finalize();
    void commit  ();
    void discard ();
    void reset   ();

    // Edits of the current target
    void add   (ConditionFamily family, Condition::Ptr condition, const std::string& identifier = {});
    void modify(ConditionFamily family, const std::string& identifier, std::vector<Condition::Ptr> replacements);
    void clear (ConditionFamily family);
    void select(ConditionFamily family, Condition::Ptr condition);

    // States handed to the analysis
    const ConditionState& initial() const { return initial_; }
    const ConditionState& target () const { return target_; }
    bool                  in_step() const { return in_step_; }
};

} // namespace fem::bc
