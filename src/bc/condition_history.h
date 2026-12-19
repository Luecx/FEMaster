/**
 * @file condition_history.h
 * @brief Defines the step-wise history of active condition definitions.
 *
 * A ConditionHistory owns everything that decides which physical conditions
 * are active in which step: the frozen initial state, the editable target
 * state, the last committed target, the logical sources used by OP=MOD/NEW
 * and the per-step collector selections.
 *
 * Outside a step, edits change the next target, not the last committed state.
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
 * @brief Manages condition definitions across analysis steps.
 *
 * Each logical source maps to one or more physical conditions. Readers form
 * a complete source key (including the component, when applicable) before
 * splitting into physical regions. Definitions are organized in three maps:
 *
 *   continued : Sources unchanged within the current step.
 *   stopped   : Original sources removed or replaced within the step.
 *   started   : Sources introduced or modified within the step.
 *
 * modify() moves an existing continued source to stopped and inserts its
 * replacement into started. clear() moves all continued sources of the
 * requested family to stopped, preserving started sources.
 *
 * Example (one family, no selections; A' replaces A, C' replaces C):
 *
 * Operation       Continued    Stopped    Started
 * ------------------------------------------------
 * Step 1:
 * begin()         -            -          -
 * modify(A)       -            -          A
 * modify(B)       -            -          A,B
 * finalize()      -            -          A,B
 * RUN ANALYSIS    -            -          A,B
 * commit()        A,B          -          -
 *
 * Step 2:
 * begin()         A,B          -          -
 * modify(A')      B            A          A'
 * modify(C)       B            A          A',C
 * clear()         -            A,B        A',C
 * finalize()      -            A,B        A',C
 * RUN ANALYSIS    -            A,B        A',C
 * commit()        A',C         -          -
 *
 * Step 3 (perturbation):
 * begin()         A',C         -          -
 * modify(C')      A'           C          C'
 * finalize()      A'           C          C'
 * RUN ANALYSIS    A'           C          C'
 * discard()       A',C         -          -
 *
 * commit() merges started into continued and clears stopped.
 * discard() merges stopped into continued and clears started.
 * No source snapshots are required. Repeated modification of a started
 * source replaces its new fragments without changing the saved original.
 *
 * The analysis runs after finalize() and before commit() or discard().
 * It receives the last committed physical state as initial, and the union
 * of continued and started source fragments and finalized selections as
 * target.
 *
 * Physical pointer membership determines additive static load scaling:
 *
 *                 Initial    Target    Without amplitude    With amplitude
 *   CONTINUED        x          x              1                  1
 *   REMOVED          x          -          1 - lambda         1 - lambda
 *   ADDED            -          x            lambda             A(t)
 *
 * For time-controlled statics, t = lambda * step_period. Static added-load
 * amplitudes satisfy A(0) = 0 and A(step_period) = 1.
 *
 * Logical source membership and physical pointer membership are distinct,
 * particularly with collectors or changes outside an active step.
 * Outside a step, modify() and clear() operate directly on continued
 * sources without changing the last committed physical state.
 */
struct ConditionHistory {
    // All physical fragments of one logical input definition
    using Conditions = std::vector<Condition::Ptr>;

private:
    // Sources by key, one map per condition family
    using SourceMap = std::unordered_map<std::string, Conditions>;
    using Sources   = std::array<SourceMap, N_CONDITION_FAMILIES>;

    // Logical source management (stopped retains the original for rollback)
    Sources continued_sources_;
    Sources stopped_sources_;
    Sources started_sources_;

    // Frozen start state and last successfully committed physical target
    ConditionState initial_;
    ConditionState committed_;

    // Target derived lazily from active sources and collector selections
    mutable ConditionState target_;
    mutable bool           target_dirty_ = true;

    // Step-local selections and the last committed selection-only conditions
    ConditionState selected_;
    ConditionState committed_selected_;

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
