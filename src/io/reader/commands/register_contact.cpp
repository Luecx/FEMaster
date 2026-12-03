/**
 * @file register_contact.cpp
 * @brief Registers frictionless nodal or surface contact.
 *
 * Contact syntax is fully resolved by the parser. Once the master/slave surface
 * sets and penalty parameters are validated, the concrete Contact object is
 * appended directly to ModelData. Model itself remains free of parser-oriented
 * constraint factories and type dispatch.
 *
 * The stored definition includes search distance, penalty stiffness, clearance
 * and optional master-normal reversal. Contact search, active-point updates and
 * force/tangent assembly remain inside the concrete contact implementation.
 *
 * @author Finn Eggers
 * @date 19.08.2026
 */

#include "register_functions.h"
#include "../../dsl/registry.h"

#include "../../../constraints/types/contact.h"
#include "../../../model/model.h"
#include "../../dsl/condition.h"
#include "../../dsl/keyword.h"

namespace fem::io::reader::commands {

void register_contact(fem::io::dsl::Registry& registry, model::Model& model) {
    registry.command("CONTACT", [&](fem::io::dsl::Command& command) {
        command.allow_if(fem::io::dsl::Condition::parent_is({"ROOT", "PART", "ASSEMBLY"}));
        command.keyword(
            fem::io::dsl::KeywordSpec::make()
                .key("MASTER").required()
                .key("SLAVE").required()
                .key("TYPE").optional("AUTO").allowed({"AUTO", "NODE_TO_SURFACE", "SURFACE_TO_SURFACE"})
                .key("PENALTY").required()
                .key("DISTANCE").optional("1e30")
                .key("CLEARANCE").optional("0")
                .key("FLIP").optional("NO").allowed({"NO", "YES"})
        );
        command.on_enter([&model](const fem::io::dsl::Keys& keys) {
            const std::string master = keys.raw("MASTER");
            const std::string slave  = keys.raw("SLAVE");

            // Part-scoped contacts run before compile() and stay part-local
            const bool local        = !model._data->compiled;
            const auto part         = model._data->parts.get();
            auto&      surface_sets = local ? part->surface_sets : model._data->surface_sets;
            auto&      node_sets = local ? part->node_sets : model._data->node_sets;
            auto&      contacts     = local ? part->contacts     : model._data->contacts;

            logging::error(surface_sets.has(master),
                "CONTACT: master surface set ", master, " does not exist");
            logging::error(surface_sets.get(master) && surface_sets.get(master)->size() > 0,
                "CONTACT: master surface set ", master, " is empty");
            const auto type = keys.raw("TYPE");
            const auto slave_surface = surface_sets.has(slave) ? surface_sets.get(slave) : nullptr;
            const auto slave_node = node_sets.has(slave) ? node_sets.get(slave) : nullptr;
            // Keep historical surface-slave decks working if names coincide.
            const bool nodal = type == "NODE_TO_SURFACE" ||
                (type == "AUTO" && !slave_surface && slave_node);
            if (nodal) {
                logging::error(slave_node && slave_node->size() > 0,
                    "CONTACT: slave node set ", slave, " is missing or empty");
                contacts.emplace_back(surface_sets.get(master), slave_node,
                    keys.get<Precision>("DISTANCE"), keys.get<Precision>("PENALTY"),
                    keys.get<Precision>("CLEARANCE"), keys.get<bool>("FLIP"));
            } else {
                logging::error(slave_surface && slave_surface->size() > 0,
                    "CONTACT: slave surface set ", slave, " is missing or empty");
                contacts.emplace_back(surface_sets.get(master), slave_surface,
                    keys.get<Precision>("PENALTY"), keys.get<Precision>("CLEARANCE"),
                    keys.get<bool>("FLIP"));
            }
        });
        command.variant(fem::io::dsl::Variant::make());
    });
}

} // namespace fem::io::reader::commands
