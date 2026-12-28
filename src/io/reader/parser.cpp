/**
 * @file parser.cpp
 * @brief Implements one-shot parsing and input-condition history resolution.
 *
 * The input file is parsed exactly once into `dsl::Deck`. Semantic model
 * construction then follows a visible dependency order: global definitions,
 * Part-local topology, Instances, `Model::compile()`, assembly materialization,
 * compiled model features and finally load cases. Scope-sensitive commands are
 * selected from their stored parent nodes instead of being replayed in parser
 * stages.
 *
 * The registered command callbacks remain the semantic implementation.
 * `ParsedCommand::enter()`, `execute()` and `leave()` control when those existing
 * callbacks run; syntax validation, variant selection and data aggregation have
 * already completed in `dsl::DeckParser`.
 *
 * In addition to syntax processing, this file owns the input-side condition
 * history. Two generations of original input identifiers may each address
 * several physical Condition pointers after a nodal TRANSFORM split. The reader
 * replaces matching target pointers without modifying prior definitions;
 * ConditionState stores active pointer membership per family.
 *
 * @see Parser
 * @see io::dsl::Deck
 * @see io::dsl::DeckParser
 * @see model::Model::compile
 *
 * @author Finn Eggers
 * @date 26.08.2026
 */

#include "parser.h"

#include "../../core/config.h"
#include "../../core/logging.h"
#include "../../loadcase/loadcase.h"
#include "../../loadcase/linear_static.h"
#include "../../loadcase/linear_transient.h"
#include "../../loadcase/nonlinear_static.h"
#include "../../model/model.h"
#include "../dsl/deck_parser.h"
#include "../dsl/file.h"
#include "../writer/writers.h"
#include "commands/register_functions.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <memory>
#include <utility>

namespace fem::io::reader {

/**
 * Constructs an idle parser and prepares the unified command documentation grammar.
 */
Parser::Parser()
    : model_(std::make_shared<model::Model>()),
      writer_("") {
    configure_documentation_registry();
}

Parser::~Parser() = default;

/**
 * Parses one complete input deck and executes its semantic commands afterwards.
 *
 * Every run owns one registry for the entire parse/process lifetime. This is
 * required because parsed command and segment pointers refer directly to that
 * registry. The file itself is consumed only once; all later dependency ordering
 * operates on the in-memory deck representation.
 *
 * @param input_path Input deck parsed exactly once.
 * @param output_path Optional base path for result files.
 * @param writer_formats Result formats enabled for analysis output.
 */
void Parser::run(const std::string& input_path,
                 const std::string& output_path,
                 const io::writer::WriterFileFormats& writer_formats) {
    // Reset all mutable state so each run represents an independent deck.
    model_ = std::make_shared<model::Model>();
    active_loadcase_.reset();
    next_loadcase_id_ = 1;
    step_state_ = StepState{};
    node_transforms.clear();
    input_path_ = input_path;
    conditions_.reset();
    accepted_state_ = model::State{};
    committed_structural_load_.reset();
    last_committed_static_nonlinear_ = false;

    // Register the complete grammar once and parse the complete source once.
    io::dsl::Registry registry;
    register_commands(registry);

    io::dsl::File       file(input_path);
    io::dsl::DeckParser deck_parser(registry);
    const io::dsl::Deck deck = deck_parser.parse(file);

    // Semantic dependencies are now explicit and independent of source order.
    process_deck(deck, input_path, output_path, writer_formats);
}

/**
 * Executes the unified FEMaster/Abaqus deck in explicit model-dependency order.
 *
 * The function deliberately spells out the semantic order from top to bottom.
 * Loops only iterate repeated input scopes such as MATERIAL, PART, ASSEMBLY,
 * COUPLING and LOADCASE; command ordering inside each scope remains visible at
 * the call site. `Model::compile()` forms the one-way boundary between sparse
 * Part/Instance topology and dense assembly materialization.
 */
void Parser::process_deck(const io::dsl::Deck&                  deck,
                          const std::string&                    input_path,
                          const std::string&                    output_path,
                          const io::writer::WriterFileFormats& writer_formats) {
    const auto& root = deck.root();

    // ---------------------------------------------------------------------
    // Global definitions required by sections and later load definitions
    // ---------------------------------------------------------------------
    root.execute_children("HEADING");

    for (const auto* material : root.children("MATERIAL")) {
        material->enter();

        material->execute_children("ELASTIC");
        material->execute_children("HYPERELASTIC");
        material->execute_children("PLASTIC");
        material->execute_children("DENSITY");
        material->execute_children("CONDUCTIVITY");
        material->execute_children("SPECIFICHEAT");
        material->execute_children("THERMALEXPANSION");
        material->execute_children("EXPANSION");

        material->leave();
    }

    root.execute_children("PROFILE");
    root.execute_children("ORIENTATION");
    root.execute_children("AMPLITUDE");

    // ---------------------------------------------------------------------
    // Default-Part topology before Model::compile()
    // ---------------------------------------------------------------------
    root.execute_children("NODE");
    root.execute_children("ELEMENT");

    root.execute_children("NSET");
    root.execute_children("ELSET");
    root.execute_children("SURFACE");
    root.execute_children("SFSET");

    root.execute_children("SOLIDSECTION");
    root.execute_children("BEAMSECTION");
    root.execute_children("BEAMGENERALSECTION");
    root.execute_children("TRUSSSECTION");
    root.execute_children("SHELLSECTION");

    root.execute_children("MASS");
    root.execute_children("ROTARYINERTIA");
    root.execute_children("SPRING");

    // ---------------------------------------------------------------------
    // Explicit Part topology before Model::compile()
    // ---------------------------------------------------------------------
    for (const auto* part : root.children("PART")) {
        part->enter();

        part->execute_children("NODE");
        part->execute_children("ELEMENT");

        part->execute_children("NSET");
        part->execute_children("ELSET");
        part->execute_children("SURFACE");
        part->execute_children("SFSET");

        part->execute_children("SOLIDSECTION");
        part->execute_children("BEAMSECTION");
        part->execute_children("BEAMGENERALSECTION");
        part->execute_children("TRUSSSECTION");
        part->execute_children("SHELLSECTION");

        part->execute_children("MASS");
        part->execute_children("ROTARYINERTIA");
        part->execute_children("SPRING");

        // Part-local constraints are instantiated per Instance by compile()
        part->execute_children("RBM");
        part->execute_children("CONNECTOR");
        part->execute_children("MPC");
        part->execute_children("CONTACT");
        part->execute_children("EQUATION");
        part->execute_children("TIE");
        part->execute_children("RIGIDBODY");
        for (const auto* coupling : part->children("COUPLING")) {
            coupling->enter();

            coupling->execute_children("KINEMATIC");
            coupling->execute_children("DISTRIBUTING");

            coupling->leave();
        }

        part->leave();
    }

    // ---------------------------------------------------------------------
    // Assembly orphan topology before Model::compile()
    // ---------------------------------------------------------------------
    for (const auto* assembly : root.children("ASSEMBLY")) {
        assembly->execute_children("NODE");
        assembly->execute_children("ELEMENT");
    }

    // ---------------------------------------------------------------------
    // Instances depend on completed Parts and orphan assembly topology
    // ---------------------------------------------------------------------
    root.execute_children("INSTANCE");

    for (const auto* assembly : root.children("ASSEMBLY")) {
        assembly->execute_children("INSTANCE");
    }

    // ---------------------------------------------------------------------
    // Transition from sparse topology to dense assembly data
    // ---------------------------------------------------------------------
    model_->compile();

    // Geometric imperfections modify the stress-free reference configuration
    // before geometry-dependent normals and solver data are prepared.
    root.execute_children("IMPERFECTION");

    // ---------------------------------------------------------------------
    // Assembly regions
    // ---------------------------------------------------------------------
    for (const auto* assembly : root.children("ASSEMBLY")) {
        assembly->execute_children("NSET");
        assembly->execute_children("ELSET");
        assembly->execute_children("SURFACE");
        assembly->execute_children("SFSET");
    }

    // Point elements own element-nodal rows. Create them and recount before
    // any element-location field exists, including FIELD, NORMAL and normals.
    root.execute_children("POINTMASS");
    model_->_data->initialize_element_enumeration();

    // ---------------------------------------------------------------------
    // Assembly properties and dense fields
    // ---------------------------------------------------------------------
    root.execute_children("FIELD");
    root.execute_children("NORMAL");

    for (const auto* assembly : root.children("ASSEMBLY")) {
        assembly->execute_children("MASS");
        assembly->execute_children("ROTARYINERTIA");
        assembly->execute_children("SPRING");

        assembly->execute_children("FIELD");
        assembly->execute_children("NORMAL");
    }

    // Initial conditions bind already materialized named fields to persistent
    // model-state handles. Temperature and velocity then remain authoritative
    // until a later analysis procedure explicitly evolves them.
    root.execute_children("INITIALCONDITION");
    root.execute_children("INITIALCONDITIONS");

    // Snapshot the parsed initial temperature independently of named FIELD
    // storage: RESUME=NO must recover it even after subsequent step commits.
    if (model_->_data->temperature) {
        model_->_data->temperature_reference =
            std::make_shared<model::Field>(*model_->_data->temperature);
    }

    // Apply initial tie adjustments before geometry-derived reference fields are completed.
    // At this point the model only holds ties instantiated from parts by compile().
    for (auto& tie : model_->_data->ties) {
        tie.adjust_geometry(*model_->_data);
    }
    root.execute_children("TIE");
    for (const auto* assembly : root.children("ASSEMBLY")) {
        assembly->execute_children("TIE");
    }

    // Complete reference normals from the final initial geometry.
    model_->build_shell_element_normals();

    // Resolve all compiled nodal bases before any CLOAD or SUPPORT is materialized.
    // Assembly sets already exist, so these assignments are independent of
    // whether their loads are declared at root, assembly or load-case scope.
    root.execute_children("TRANSFORM");
    for (const auto* assembly : root.children("ASSEMBLY")) {
        assembly->execute_children("TRANSFORM");
    }

    // ---------------------------------------------------------------------
    // Root-level topology-dependent constraints
    // ---------------------------------------------------------------------
    root.execute_children("RBM");
    root.execute_children("CONNECTOR");
    root.execute_children("MPC");
    root.execute_children("CONTACT");
    root.execute_children("EQUATION");

    // ---------------------------------------------------------------------
    // Assembly-level topology-dependent constraints
    // ---------------------------------------------------------------------
    for (const auto* assembly : root.children("ASSEMBLY")) {
        assembly->execute_children("RBM");
        assembly->execute_children("CONNECTOR");
        assembly->execute_children("MPC");
        assembly->execute_children("CONTACT");
        assembly->execute_children("EQUATION");
    }

    // ---------------------------------------------------------------------
    // Couplings
    // ---------------------------------------------------------------------
    root.execute_children("RIGIDBODY");
    for (const auto* coupling : root.children("COUPLING")) {
        coupling->enter();

        coupling->execute_children("KINEMATIC");
        coupling->execute_children("DISTRIBUTING");

        coupling->leave();
    }

    for (const auto* assembly : root.children("ASSEMBLY")) {
        assembly->execute_children("RIGIDBODY");
        for (const auto* coupling : assembly->children("COUPLING")) {
            coupling->enter();

            coupling->execute_children("KINEMATIC");
            coupling->execute_children("DISTRIBUTING");

            coupling->leave();
        }
    }

    // ---------------------------------------------------------------------
    // Result writers, condition definitions and sequential analysis execution
    // ---------------------------------------------------------------------
    initialize_writers(input_path, output_path, writer_formats);

    // Topology and geometric constraints are complete. Execute only condition
    // definitions and analyses in source order so later root-level history or
    // named definitions cannot change the state of an earlier solve.
    auto is_condition_command = [](const std::string& name) {
        return name == "BOUNDARY" || name == "SUPPORT" || name == "CLOAD" || name == "DLOAD"
            || name == "DSLOAD" || name == "PLOAD" || name == "VLOAD"
            || name == "INERTIALOAD" || name == "TEMPERATURE"
            || name == "HEATFLUX" || name == "CONVECTION" || name == "CFLUX"
            || name == "DSFLUX" || name == "SFILM" || name == "RADIATION";
    };

    for (const auto* command : root.children()) {
        const auto& name = command->command().name_;
        if (is_condition_command(name)) {
            command->execute();
        } else if (name == "ASSEMBLY") {
            // Assembly-level condition targets already resolve compiled regions
            for (const auto* child : command->children()) {
                if (is_condition_command(child->command().name_)) {
                    child->execute();
                }
            }
        } else if (name == "OVERVIEW") {
            // Report the model after preceding named definitions have been read
            command->execute();
        } else if (name == "LOADCASE") {
            // The native loadcase builds its analysis directly on entering.
            command->enter();
            command->execute_children();
            command->leave();
        } else if (name == "STEP") {
            // STEP is purely a scope. Exactly one procedure constructs the analysis,
            // and its final ENDSTEP child executes it after all conditions/output.
            const auto children = command->children();
            logging::error(children.size() == 1,
                "STEP requires exactly one analysis procedure");

            const auto* procedure = children.front();
            const auto& procedure_name = procedure->command().name_;
            logging::error(procedure_name == "STATIC" || procedure_name == "FREQUENCY"
                        || procedure_name == "BUCKLE" || procedure_name == "DYNAMIC"
                        || procedure_name == "STEADYSTATEDYNAMICS"
                        || procedure_name == "HEATTRANSFER",
                "STEP: unsupported analysis procedure ", procedure_name);

            const auto entries = procedure->children();
            logging::error(!entries.empty() && entries.back()->command().name_ == "ENDSTEP",
                "STEP requires END STEP after the procedure commands");

            command->enter();
            procedure->enter();
            for (const auto* entry : entries) entry->execute();
            procedure->leave();
            command->leave();
        }
    }

    close_writers();
}

/**
 * Initializes enabled result writers from the requested output path and publishes
 * the compiled model topology before any load case starts writing frames.
 */
void Parser::initialize_writers(const std::string&                    input_path,
                                const std::string&                    output_path,
                                const io::writer::WriterFileFormats& writer_formats) {
    std::string writer_base = output_path.empty() ? input_path : output_path;
    for (const std::string& ext : { std::string(".res"),  std::string(".frd"),
                                    std::string(".femr"), std::string(".inp")}) {
        if (writer_base.size() >= ext.size()
         && writer_base.compare(writer_base.size() - ext.size(), ext.size(), ext) == 0) {
            writer_base.resize (writer_base.size() - ext.size());
            break;
        }
    }

    writer_ = io::writer::ResultWriters(writer_base, writer_formats);
    writer_.write_model_data(*model_->_data);
}

/**
 * Flushes and closes every enabled result writer after semantic analysis processing.
 */
void Parser::close_writers() {
    writer_.close();
}

/**
 * Prints one requested view of the registered FEMaster command grammar.
 */
void Parser::document(const DocOptions& opts) const {
    using A = DocOptions::Action;
    using F = DocOptions::Format;
    using V = DocOptions::Verbosity;

    if (opts.format != F::Text) {
        std::cout << "(Note) Only text output is implemented currently. Falling back to text.\n\n";
    }

    switch (opts.action) {
        case A::List:       documentation_registry_.print_index(); break;
        case A::Show:       documentation_registry_.print_help(opts.cmd, opts.verbosity == V::Compact); break;
        case A::Tokens:     documentation_registry_.print_tokens(opts.cmd); break;
        case A::Variants:   documentation_registry_.print_variants(opts.cmd); break;
        case A::Search:     documentation_registry_.print_search(opts.query, opts.regex); break;
        case A::WhereToken: documentation_registry_.print_where_token(opts.query); break;
        case A::All:        documentation_registry_.print_help({}, false); break;
    }
}

/**
 * Returns the mutable model currently constructed or analyzed by the parser.
 */
model::Model& Parser::model() {
    logging::error(model_ != nullptr,
        "Parser: model is not initialized");
    return *model_;
}

/**
 * Returns the model currently constructed or analyzed by the parser.
 */
const model::Model& Parser::model() const {
    logging::error(model_ != nullptr,
        "Parser: model is not initialized");
    return *model_;
}

const io::dsl::Registry& Parser::registry() const { return documentation_registry_; }

/**
 * Activates a load case and supplies its parser-owned analysis context.
 */
void Parser::begin_loadcase(loadcase::LoadCase::Ptr loadcase) {
    logging::error(active_loadcase_ == nullptr,
        "Parser: nested load cases are not supported");
    logging::error(loadcase != nullptr,
        "Parser: cannot activate a null load case");
    logging::error(model_ != nullptr,
        "Parser: cannot activate a load case without a model");

    loadcase->id     = next_loadcase_id_++;
    loadcase->writer = &writer_;
    loadcase->model  = model_.get();
    if (step_state_.step_active) {
        loadcase->resume       = step_state_.resume;
        loadcase->perturbation = step_state_.perturbation;
    }

    // A regular linear solve always uses the reference tangent. Do not
    // silently follow a nonlinear state with a total linear solve while
    // claiming continuation; use a tangent perturbation or RESUME=NO.
    if (auto* linear = loadcase->as<loadcase::LinearStatic>()) {
        logging::error(!loadcase->resume || loadcase->perturbation ||
                       !last_committed_static_nonlinear_,
            "LINEARSTATIC after NONLINEARSTATIC with RESUME=YES is not supported; "
            "use PERTURBATION or start an independent step with RESUME=NO");
        linear->step_start_load = loadcase->perturbation && loadcase->resume
            ? committed_structural_load_ : nullptr;
    }

    // Prepare an independent temperature target BEFORE step-local keywords
    // execute. A fresh step starts from the original reference on RESUME=NO.
    auto& data = *model_->_data;
    const auto& temperature_base = loadcase->resume
        ? data.temperature : data.temperature_reference;
    data.temperature_target = temperature_base
        ? std::make_shared<model::Field>(*temperature_base) : nullptr;

    // Only a linear-static tangent perturbation needs the previously committed
    // structural load baseline. Frequency extraction and eigenvalue buckling
    // remain valid in a PERTURBATION step without a preceding static analysis.
    if (loadcase->perturbation && loadcase->as<loadcase::LinearStatic>()) {
        logging::error(loadcase->resume,
            "LINEARSTATIC PERTURBATION requires RESUME=YES");
        logging::error(global_config.datacheck_only || committed_structural_load_ != nullptr,
            "LINEARSTATIC PERTURBATION requires a prior committed structural static state");
    }

    // Output requests are configured while the step is parsed, but derived
    // fields are recovered later during run(). Bind the model before exposing
    // the active load case to any child output command.
    loadcase->output.bind(model_.get());

    // Freeze the last accepted prescriptions; step keywords edit the target
    conditions_.begin();
    active_loadcase_ = std::move(loadcase);
}

/**
 * @brief Runs one analysis with direct and selected collector conditions.
 *
 * The condition history first inserts the selected collector definitions into
 * the step target. The load case receives copies of the initial and target
 * states, which share the physical definitions.
 *
 * After a successful run the history commits the target as the start of the
 * next step. Perturbation steps are discarded and leave the history unchanged.
 *
 * The solver obtains start/target interpolation from the concrete condition
 * implementations; this method only drives the history lifecycle.
 */
void Parser::end_loadcase() {
    logging::error(active_loadcase_ != nullptr,
        "Parser: cannot end a load case when none is active");

    auto loadcase = std::move(active_loadcase_);

    // Insert the selected collectors and hand both states to the analysis
    conditions_.finalize();
    // Independent analyses restore the reference geometry, so no previously
    // committed load may act at the start of their load ramp.
    loadcase->initial_conditions = loadcase->resume ? conditions_.initial() : bc::ConditionState{};
    loadcase->target_conditions  = conditions_.target();

    // Static amplitudes describe the path of newly activated loads only.
    // The two-state intersection keeps unchanged loads constant; removed loads
    // decay from their nominal value. Require a zero-to-one history for added
    // loads so that their final physical magnitude can be carried into the
    // following step without storing a separate per-condition end factor.
    const std::string analysis_type = loadcase->type_name();
    const bool static_analysis =
        analysis_type == "LINEARSTATIC" ||
        analysis_type == "NONLINEARSTATIC" ||
        analysis_type == "LINEARSTATICTOPO" ||
        analysis_type == "LINEARBUCKLING";

    if (static_analysis) {
        const auto* linear    = loadcase->as<loadcase::LinearStatic>();
        const auto* nonlinear = loadcase->as<loadcase::NonlinearStatic>();

        // Linear and nonlinear static procedures supply their own physical
        // period; the buckling preload uses the unit step-time convention.
        Precision step_period = Precision(1);
        if (linear)    step_period = linear->step_period;
        if (nonlinear) step_period = nonlinear->step_period;

        const bool      arc_length = nonlinear && nonlinear->control == loadcase::NonlinearControl::ArcLength;
        const Precision tolerance  = Precision(1e-10);

        for (const auto family : bc::STRUCTURAL_LOAD_FAMILIES) {
            for (const auto& condition : loadcase->target_conditions.get(family)) {
                // Only target-only definitions need a new amplitude evaluation.
                // Shared pointers identify continued loads without modifying
                // the reusable definitions or their collector ownership.
                if (loadcase->initial_conditions.contains(family, condition)
                    || !condition->amplitude_) continue;

                // Riks assumes a proportional load vector with a constant
                // derivative with respect to the arc-length load parameter.
                logging::error(!arc_length,
                    "NONLINEARSTATIC RIKS does not support newly activated load AMPLITUDE");

                const Precision start = condition->amplitude_->evaluate(Precision(0));
                const Precision end   = condition->amplitude_->evaluate(step_period);

                logging::error(std::isfinite(start) && std::isfinite(end)
                            && std::abs(start) <= tolerance
                            && std::abs(end - Precision(1)) <= tolerance,
                    "Static load AMPLITUDE ", condition->amplitude_->name,
                    " must satisfy A(0)=0 and A(STEP PERIOD)=1");
            }
        }
    }

    // Restore the reference configuration for independent analyses.
    // Structural analyses consume prescribed target temperatures and require
    // complete input fields. Heat transfer instead computes its target and
    // validates the unsolved nodes against the available start state.
    loadcase->state = std::move(accepted_state_);
    loadcase->prepare_state();
    if (loadcase->type_name() != "STEADYHEATTRANSFER"
        && !global_config.datacheck_only
        && model_->_data->temperature_target) {
        const auto& temperature = *model_->_data->temperature_target;
        for (Index node = 0; node < temperature.rows(); ++node) {
            logging::error(std::isfinite(temperature(node, 0)),
                "TEMPERATURE: no finite temperature specified for node ", node);
        }
    }

    loadcase->run();

    // The analysis hands back its last accepted state. Perturbations only read
    // it, so it is unchanged in that case.
    accepted_state_ = std::move(loadcase->state);

    // Perturbations are trial evaluations only. The committed input identities,
    // state and load baseline remain untouched without any restore operations.
    if (loadcase->perturbation) {
        conditions_.discard();
        model_->_data->temperature_target.reset();
        return;
    }

    // Commit only the successful target as the start of the next step
    conditions_.commit();

    // Commit the mechanical force baseline only for converged static states.
    if (loadcase->committed_structural_load) {
        committed_structural_load_ = std::move(loadcase->committed_structural_load);
        last_committed_static_nonlinear_ = loadcase->type_name() == "NONLINEARSTATIC";
    } else {
        // A non-static step does not establish a matching static load baseline.
        // Never reuse a stale force snapshot in a later perturbation solve.
        committed_structural_load_.reset();
        last_committed_static_nonlinear_ = global_config.datacheck_only &&
                                           analysis_type == "NONLINEARSTATIC";
    }
    model_->_data->temperature = std::move(model_->_data->temperature_target);
    accepted_state_.temperature = model_->_data->temperature
        ? *model_->_data->temperature : model::Field{};
}

/**
 * Returns the load case currently configured by consecutive parser commands.
 */
loadcase::LoadCase* Parser::active_loadcase() {
    return active_loadcase_.get();
}

StepState& Parser::step_state() {
    return step_state_;
}

const StepState& Parser::step_state() const {
    return step_state_;
}

/**
 * Selects the explicit named target for a reusable structural load definition.
 *
 * Only a non-empty user-supplied name activates collector storage. Direct
 * analysis conditions bypass this operation and update LoadCase::target_conditions.
 * Activation for a solve belongs to LOADS and is independent of this insertion
 * target; defining a named collector does not automatically apply its entries.
 *
 * @param name Non-empty name of the collector being defined.
 * @return Name of the activated definition target.
 */
std::string Parser::activate_load_collector(const std::string& name) {
    // Reject unnamed definition targets before creating persistent model storage
    logging::error(!name.empty(),
        "Named load collector definitions require NAME");

    // Activate only the reusable definition target; solve activation belongs to the DSL
    model()._data->load_cols.activate(name);
    return name;
}

/**
 * Rebuilds the persistent registry used for command-language documentation.
 */
void Parser::configure_documentation_registry() {
    documentation_registry_ = io::dsl::Registry{};
    register_commands(documentation_registry_);
}

/**
 * Registers the unified FEMaster/Abaqus command grammar exactly once per run.
 *
 * Registration describes syntax and semantic callbacks only. No parser stage or
 * command activation mode is attached to the grammar; execution timing belongs
 * exclusively to `process_deck()`.
 */
void Parser::register_commands(io::dsl::Registry& registry) {
    logging::error(model_ != nullptr,
        "Parser: model must exist before registering commands");

    auto& mdl = *model_;

    // Semantic Part/Instance topology and scope-aware assembly commands
    commands::register_part        (registry, mdl);
    commands::register_end_part    (registry, mdl);
    commands::register_assembly    (registry);
    commands::register_end_assembly(registry);
    commands::register_instance    (registry, mdl);
    commands::register_end_instance(registry);
    commands::register_node        (registry, mdl);
    commands::register_imperfection(registry, mdl, *this);
    commands::register_element     (registry, mdl);
    commands::register_nset        (registry, mdl);
    commands::register_elset       (registry, mdl);
    commands::register_surface     (registry, mdl);
    commands::register_sfset       (registry, mdl);

    // Root model and native load-case terminator scopes
    registry.command("MODEL", [](io::dsl::Command& command) {
        command.allow_if(io::dsl::Condition::parent_is("ROOT"));
        command.keyword(io::dsl::KeywordSpec::make().key("NAME").optional());
        command.variant(io::dsl::Variant::make());
    });
    registry.command("END", [](io::dsl::Command& command) {
        command.allow_if(io::dsl::Condition::parent_is("LOADCASE"));
        command.closes_parent();
        command.variant(io::dsl::Variant::make());
    });

    // Field, material, profile and section definitions
    commands::register_heading(registry);
    commands::register_field(registry, mdl);
    commands::register_normal(registry, mdl);
    commands::register_material(registry, mdl);
    commands::register_elastic(registry, mdl);
    commands::register_hyperelastic(registry, mdl);
    commands::register_plastic(registry, mdl);
    commands::register_density(registry, mdl);
    commands::register_conductivity(registry, mdl);
    commands::register_specific_heat(registry, mdl);
    commands::register_expansion(registry, mdl);
    commands::register_orientation(registry, mdl);
    commands::register_profile(registry, mdl);
    commands::register_solid_section(registry, mdl);
    commands::register_beam_section(registry, mdl);
    commands::register_truss_section(registry, mdl);
    commands::register_shell_section(registry, mdl);
    commands::register_mass(registry, mdl);
    commands::register_rotary_inertia(registry, mdl);
    commands::register_spring(registry, mdl);

    // Loads, constraints, features and model diagnostics
    commands::register_transform(registry, *this);
    commands::register_cload(registry, *this);
    commands::register_dload(registry, *this);
    commands::register_dsload(registry, *this);
    commands::register_pload(registry, *this);
    commands::register_vload(registry, *this);
    commands::register_inertialload(registry, *this);
    commands::register_initial_condition(registry, mdl);
    commands::register_thermal_conditions(registry, *this);
    commands::register_rbm(registry, mdl);
    commands::register_support(registry, *this);
    commands::register_boundary(registry, *this);
    commands::register_amplitude(registry, mdl);
    commands::register_connector(registry, mdl);
    commands::register_mpc(registry, mdl);
    commands::register_coupling(registry, mdl);
    commands::register_tie(registry, mdl);
    commands::register_contact(registry, mdl);
    commands::register_point_mass(registry, mdl);
    commands::register_overview(registry, mdl);
    commands::register_equation(registry, mdl);

    // Load-case creation, solver settings and result requests
    commands::register_loadcase_begin(registry, *this);
    commands::register_step(registry, *this);
    commands::register_loadcase_supports(registry, *this);
    commands::register_loadcase_loads(registry, *this);
    commands::register_loadcase_thermals(registry, *this);
    commands::register_loadcase_solver(registry, *this);
    commands::register_loadcase_constraintmethod(registry, *this);
    commands::register_loadcase_frequency(registry, *this);
    commands::register_loadcase_request_stiffness(registry, *this);
    commands::register_loadcase_request_stgeom(registry, *this);
    commands::register_loadcase_numeigenvalues(registry, *this);
    commands::register_loadcase_sigma(registry, *this);
    commands::register_loadcase_topodensity(registry, *this);
    commands::register_loadcase_topoorient(registry, *this);
    commands::register_loadcase_topoexponent(registry, *this);
    commands::register_loadcase_constraintsummary(registry, *this);
    commands::register_loadcase_nonlinear(registry, *this);
    commands::register_loadcase_time(registry, *this);
    commands::register_loadcase_write_every(registry, *this);
    commands::register_loadcase_damping(registry, *this);
    commands::register_loadcase_newmark(registry, *this);
    commands::register_loadcase_initialvelocity(registry, *this);
    commands::register_loadcase_inertiarelief(registry, *this);
    commands::register_loadcase_rebalance(registry, *this);
    commands::register_output(registry, *this);
}

} // namespace fem::io::reader
