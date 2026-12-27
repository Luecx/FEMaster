/**
 * @file loadcase.h
 * @brief Declares the base class for load-case execution.
 *
 * Load cases contain analysis settings and execute a solution procedure.
 * Each load case owns frozen initial and editable target condition states;
 * the compiled FE model supplies geometry and material data for assembly.
 *
 * @see src/loadcase/loadcase.cpp
 * @author Finn Eggers
 * @date 06.03.2025
 */

#pragma once

#include "../core/castable.h"
#include "../constraints/constraint_groups.h"
#include "../model/model.h"
#include "../io/writer/writers.h"
#include "../io/writer/output_request_handler.h"
#include "../model/state.h"
#include "../model/system_dofs.h"

#include <memory>
#include <string>

namespace fem {
namespace loadcase {

/**
 * @brief Common runtime interface for finite-element analyses.
 *
 * A load case stores the analysis settings collected from consecutive input
 * commands and executes one concrete solution procedure against a model. The
 * parser owns active load cases through @ref Ptr and supplies their sequential
 * identifier, result writer and model when `Parser::begin_loadcase()` opens the
 * corresponding definition scope.
 *
 * The identifier and dependency pointers are therefore not yet bound on a
 * freshly constructed concrete load case and become valid before any setting
 * command can observe it. Derived classes provide the canonical input-deck type
 * name and implement the analysis through the lifecycle hooks called by @ref run.
 *
 * The reader resolves direct and collector input into the step target state.
 * Solvers evaluate initial and target contributions without mutating definitions.
 *
 * Castable provides mutable and const runtime access to concrete implementations.
 *
 * The writer and model pointers are non-owning. Their lifetime is controlled by
 * the parser and covers the complete execution of every active load case.
 */
struct LoadCase : public Castable {
    // Owning polymorphic load-case pointer
    using Ptr = std::unique_ptr<LoadCase>;

    // Parser-assigned identity and shared analysis dependencies
    Index                      id     = -1;
    io::writer::ResultWriters* writer = nullptr;
    model::Model*              model  = nullptr;

    // Accepted state of the analysis. The parser hands it over at the start of the
    // step and carries it into the next one. It never contains trial values.
    model::State state;

    // Step-owned input conditions. The initial state is frozen while the parser
    // edits only the target state; no active conditions live in ModelData.
    bc::ConditionState initial_conditions;
    bc::ConditionState target_conditions;

    // Per-step output requests, provided basis fields and lazy recovered fields
    io::writer::OutputRequestHandler output;

    // State continuation and diagnostic settings
    bool resume             = false;
    bool perturbation       = false;
    bool report_constraints = false;

    // Final applied structural load, filled only by committed static analyses.
    // The parser carries it across resumed steps without inspecting mutable loads.
    model::Field::Ptr committed_structural_load = nullptr;


    // Construction and destruction
    virtual ~LoadCase() = default;

    // Concrete analysis identity and execution of the common lifecycle
    virtual std::string type_name() const = 0;
    void                run();

    // Prepare persistent state
    void prepare_state();

    // Evaluate a transition or the nominal active target at analysis time. A
    // non-null load_tangent receives the follower-load derivative df/du in the
    // equation numbering of system_dof_ids.
    model::Field build_step_load_matrix  (Precision                time,
                                          Precision                progress,
                                          const model::SystemDofs& system_dof_ids,
                                          TripletList*             load_tangent) const;
    model::Field build_target_load_matrix(Precision time) const;

    // Assigned load-case identifier
    Index get_id() const { return id; }

protected:
    // Lifecycle hooks called by run(). validate() also runs for a datacheck.
    // prepare() runs before sections and element caches are initialized,
    // execute() contains the numerical procedure and finish() releases
    // analysis-specific state, also when prepare() or execute() throws.
    virtual void validate() const = 0;
    virtual void prepare ()       {}
    virtual void execute ()       = 0;
    virtual void finish  ()       noexcept {}

    // Log the analysis banner
    void print_banner(const std::string& title) const;

    // Log the equation origins and sizes collected from the current model state
    void report_constraint_groups(const constraint::ConstraintGroups& groups) const;
};
} // namespace loadcase
} // namespace fem
