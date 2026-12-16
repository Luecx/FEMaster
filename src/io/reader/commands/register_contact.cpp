/**
 * @file register_contact.cpp
 * @brief Registers frictionless penalty contact.
 *
 * The master is always a surface set. A slave surface set creates
 * surface-to-surface mortar contact, a slave node set node-to-surface contact.
 * TYPE=AUTO resolves the slave name as surface set first and falls back to a
 * node set; NODE_TO_SURFACE and SURFACE_TO_SURFACE force the formulation.
 *
 * @author Finn Eggers
 * @date 19.08.2026
 */

#include "register_functions.h"
#include "../../dsl/registry.h"

#include "../../../constraints/types/contact_node_to_surface.h"
#include "../../../constraints/types/contact_surface_to_surface.h"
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
            const std::string type   = keys.raw("TYPE");

            // Part-scoped contacts run before compile() and stay part-local
            const bool local        = !model._data->compiled;
            const auto part         = model._data->parts.get();
            auto&      surface_sets = local ? part->surface_sets     : model._data->surface_sets;
            auto&      node_sets    = local ? part->node_sets        : model._data->node_sets;
            auto&      surface_pair = local ? part->surface_contacts : model._data->surface_contacts;
            auto&      node_pair    = local ? part->node_contacts    : model._data->node_contacts;

            logging::error(surface_sets.has(master) && surface_sets.get(master)->size() > 0,
                "CONTACT: master surface set ", master, " is missing or empty");

            const bool nodal = type == "NODE_TO_SURFACE"
                || (type == "AUTO" && !surface_sets.has(slave) && node_sets.has(slave));

            const Precision distance  = keys.get<Precision>("DISTANCE");
            const Precision penalty   = keys.get<Precision>("PENALTY");
            const Precision clearance = keys.get<Precision>("CLEARANCE");
            const bool      flip      = keys.get<bool>("FLIP");

            if (nodal) {
                logging::error(node_sets.has(slave) && node_sets.get(slave)->size() > 0,
                    "CONTACT: slave node set ", slave, " is missing or empty");
                node_pair.emplace_back(surface_sets.get(master), node_sets.get(slave),
                                       distance, penalty, clearance, flip);
            } else {
                logging::error(surface_sets.has(slave) && surface_sets.get(slave)->size() > 0,
                    "CONTACT: slave surface set ", slave, " is missing or empty");
                surface_pair.emplace_back(surface_sets.get(master), surface_sets.get(slave),
                                          distance, penalty, clearance, flip);
            }
        });
        command.variant(fem::io::dsl::Variant::make());
    });
}

} // namespace fem::io::reader::commands
