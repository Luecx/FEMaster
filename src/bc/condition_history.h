/**
 * @file condition_history.h
 * @brief Defines the step-wise history of active condition definitions.
 *
 * A ConditionHistory owns everything that decides which physical conditions
 * are active in which step: the frozen initial state, the editable target
 * state, the last committed target, the logical sources used by OP=MOD/NEW
 * and the per-step collector selections.
 *
 * Outside a step, edits change the target that the next step starts from.
 * Inside a step, edits change only the step target. A successful step commits
 * its target as the initial state of the following step; a perturbation step
 * is discarded and leaves the history unchanged.
 *
 * The history knows neither load cases nor input syntax. Readers translate
 * keywords into modify/clear/select calls, and analyses read the initial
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
 * @brief Step history of logical sources and selected collector conditions.
 *
 * One source owns all physical fragments of a single input definition. Readers
 * construct complete source keys (including the component, when applicable)
 * before splitting into physical regions. History never inspects Conditions.
 */
struct ConditionHistory {
    // Physical fragments of one source and one selected collector condition
    using Conditions = std::vector<Condition::Ptr>;
    using Selection  = std::pair<ConditionFamily, Condition::Ptr>;

private:
    // Fragments of one source and whether it existed before the current step
    struct Definition {
        Conditions conditions;
        bool       inherited;
    };

    // Sources by key, one map per condition family
    using SourceMap = std::unordered_map<std::string, Definition>;
    using Sources   = std::array<SourceMap, N_CONDITION_FAMILIES>;

    // Logical direct definitions, with a snapshot for perturbation rollback
    Sources sources_;
    Sources rollback_sources_;

    // Frozen start state and last successfully committed physical target
    ConditionState initial_;
    ConditionState committed_;

    // Target derived from sources and applicable collector selections. It is
    // rebuilt lazily, so parsing many rows does not repeatedly flatten the map.
    mutable ConditionState         target_;
    mutable bool                   target_dirty_ = true;
    mutable std::vector<Selection> activated_;

    // Collector selections of the current and of the last committed step
    std::vector<Selection> selected_;
    std::vector<Selection> committed_selected_;

    // Step state between begin() and commit() or discard()
    bool in_step_   = false;
    bool finalized_ = false;

public:
    // Step lifecycle
    void begin   ();
    void finalize();
    void commit  ();
    void discard ();
    void reset   ();

    // Replace an entire logical source atomically, or clear inherited sources.
    // Empty replacement vectors are ignored; nonempty source keys are required.
    void modify(ConditionFamily family, const std::string& source, Conditions replacements);
    void clear (ConditionFamily family);

    // Per-step collector selections are independent of direct sources
    void select(ConditionFamily family, Condition::Ptr condition);

    // States handed to the analysis
    const ConditionState& initial() const { return initial_; }
    const ConditionState& target () const;
    bool                  in_step() const { return in_step_; }
};

} // namespace fem::bc
