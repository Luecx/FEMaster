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
 * name and implement the actual analysis in @ref run.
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

    // Concrete analysis identity and execution
    virtual std::string type_name() const = 0;
    virtual void run() final;

    // Prepare persistent state and store a converged static configuration
    void prepare_state() const;
    void commit_state(const model::Field& displacement) const;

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
    // Validate even in datacheck mode; prepare only for a numerical analysis.
    // prepare() runs before element caches are initialized. solve() contains
    // the numerical procedure. finish() releases analysis-specific resources,
    // including on failure, before the common element caches are released.
    virtual void validate() const = 0;
    virtual void prepare() {}
    virtual void solve() = 0;
    virtual void finish() noexcept {}

    void print_banner(const char* title) const;
};
} // namespace loadcase
} // namespace fem
