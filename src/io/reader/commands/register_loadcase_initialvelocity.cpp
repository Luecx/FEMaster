/**
 * @file register_loadcase_initialvelocity.cpp
 * @brief Registers nodal initial velocities for transient analyses.
 *
 * The `INITIALVELOCITY` child command resolves a named node field and assigns it
 * to the active `Transient` load case. Validation requires node-domain storage
 * with six generalized velocity components per node so translations and
 * rotations match the solver DOF layout.
 *
 * Projection into active and constrained coordinates is deferred to transient
 * initialization after the model DOF map has been assembled.
 *
 * @author Finn Eggers
 * @date 19.08.2026
 */

#include "register_functions.h"
#include "../../dsl/registry.h"

#include <string>

#include "../parser.h"
#include "../../dsl/condition.h"
#include "../../dsl/keyword.h"
#include "../../../core/logging.h"
#include "../../../data/field.h"

#include "../../../loadcase/linear_transient.h"

namespace fem::io::reader::commands {

void register_loadcase_initialvelocity(fem::io::dsl::Registry& registry, Parser& parser) {
    registry.command("INITIALVELOCITY", [&](fem::io::dsl::Command& command) {
        command.allow_if(fem::io::dsl::Condition::parent_is({"LOADCASE", "STATIC", "FREQUENCY", "BUCKLE", "DYNAMIC", "STEADYSTATEDYNAMICS"}));
        command.doc("Set initial velocity for transient analysis from a node FIELD. Usage: *INITIALVELOCITY, FIELD=NAME");

        command.keyword(
            fem::io::dsl::KeywordSpec::make()
                .key("FIELD").required().doc("Name of a node field with 6 components (ux,uy,uz,rx,ry,rz)")
        );

        command.on_enter([&parser](const fem::io::dsl::Keys& keys) {
            auto* base = parser.active_loadcase();
            logging::error(base != nullptr,
                "INITIALVELOCITY must appear inside *LOADCASE.");

            const std::string field = keys.raw("FIELD");

            if (auto* lc = base->as<fem::loadcase::Transient>()) {
                // Resolve field now and attach pointer directly
                auto& mdl = parser.model();
                auto fptr = mdl._data->get_field(field);
                logging::error(fptr != nullptr,
                    "Initial velocity field ", field, " does not exist");
                logging::error(fptr->domain == fem::model::FieldDomain::NODE,
                    "Initial velocity field ", field, " must be a node field");
                logging::error(fptr->components() == 6,
                    "Initial velocity field ", field, " must have exactly 6 components");
                lc->initial_velocity = fptr;
                return;
            }

            logging::error(false,
                "INITIALVELOCITY not supported for loadcase type " + base->type_name());
        });

        // No data lines for this command
        command.variant(fem::io::dsl::Variant::make());
    });
}

} // namespace fem::io::reader::commands
