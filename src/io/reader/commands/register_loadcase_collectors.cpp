/**
 * @file register_loadcase_collectors.cpp
 * @brief Registers named load, support and thermal collector selection for analyses.
 *
 * LOADS, SUPPORTS and THERMALS share the same DSL structure and selection semantics.
 * Named definitions are resolved against their respective model registries
 * and selected for the current analysis without modifying direct condition
 * history. The parser inserts selected definitions only during the solve.
 */

#include "register_functions.h"
#include "../../dsl/registry.h"
#include "../parser.h"

#include "../../../core/logging.h"
#include "../../../model/model.h"
#include "../../../bc/thermal/temperature.h"
#include "../../../bc/thermal/heat_flux.h"
#include "../../../bc/thermal/concentrated_heat_flux.h"
#include "../../../bc/thermal/convection.h"
#include "../../../bc/thermal/radiation.h"
#include "../../../loadcase/loadcase.h"

#include <array>
#include <string>

namespace fem::io::reader::commands {
namespace {

// All thermal families share one named group, but the thermal assembler uses
// independent active families for constraints, heat sources and operators.
bc::ConditionFamily thermal_family(const bc::Condition::Ptr& condition) {
    if (dynamic_cast<bc::Temperature*>(condition.get()))          return bc::TEMPERATURE;
    if (dynamic_cast<bc::HeatFlux*>(condition.get()))             return bc::HEAT_FLUX;
    if (dynamic_cast<bc::ConcentratedHeatFlux*>(condition.get())) return bc::CFLUX;
    if (dynamic_cast<bc::Convection*>(condition.get()))           return bc::CONVECTION;
    if (dynamic_cast<bc::Radiation*>(condition.get()))            return bc::RADIATION;
    logging::error(false, "THERMALS: collector contains a non-thermal condition");
    return bc::N_CONDITION_FAMILIES;
}

void register_collector_selection(dsl::Registry& registry, Parser& parser,
                                  bc::ConditionFamily family) {
    const bool supports = family == bc::SUPPORT;
    const bool thermals = family == bc::TEMPERATURE;
    const std::string command_name = thermals ? "THERMALS" : supports ? "SUPPORTS" : "LOADS";

    registry.command(command_name, [&parser, family, supports, thermals, command_name](dsl::Command& command) {
        if (thermals) {
            command.allow_if(dsl::Condition::parent_is({"LOADCASE", "HEATTRANSFER"}));
        } else {
            command.allow_if(dsl::Condition::parent_is({
                "LOADCASE", "STATIC", "FREQUENCY", "BUCKLE", "DYNAMIC", "STEADYSTATEDYNAMICS"
            }));
        }
        command.doc(thermals
            ? "Assign named thermal collectors to the active heat-transfer analysis."
            : supports
            ? "Assign named support collectors to the active analysis step."
            : "Assign named load collectors to the active analysis step.");

        command.variant(dsl::Variant::make()
            .segment(dsl::Segment::make()
                .range(dsl::LineRange{}.min(1))
                .pattern(dsl::Pattern::make()
                    .fixed<std::string, 16>()
                        .name(thermals ? "THERMAL" : supports ? "SUPP" : "LOAD")
                        .desc(thermals ? "Thermal collector names" : supports ? "Support collector names" : "Load collector names")
                        .on_missing(std::string{}).on_empty(std::string{})
                )
                .bind([&parser, family, supports, thermals, command_name](const std::array<std::string, 16>& names) {
                    logging::error(parser.active_loadcase() != nullptr,
                        command_name, " must appear inside an active analysis step");

                    logging::error(!thermals || parser.active_loadcase()->type_name() == "STEADYHEATTRANSFER",
                        "THERMALS requires a heat-transfer analysis");
                    auto& model_data = *parser.model()._data;
                    auto& collectors = thermals ? model_data.thermal_cols
                                                : supports ? model_data.supp_cols : model_data.load_cols;

                    for (const auto& name : names) {
                        if (name.empty()) continue;

                        logging::error(collectors.has(name),
                            command_name, ": collector ", name, " does not exist");
                        const auto collector = collectors.get(name);
                        logging::error(collector != nullptr,
                            command_name, ": collector ", name, " is not initialized");

                        for (const auto& condition : *collector) {
                            parser.select_collector_condition(thermals ? thermal_family(condition) : family, condition);
                        }
                    }
                })
            )
        );
    });
}

} // namespace

void register_loadcase_loads(dsl::Registry& registry, Parser& parser) {
    register_collector_selection(registry, parser, bc::CLOAD);
}

void register_loadcase_supports(dsl::Registry& registry, Parser& parser) {
    register_collector_selection(registry, parser, bc::SUPPORT);
}

void register_loadcase_thermals(dsl::Registry& registry, Parser& parser) {
    register_collector_selection(registry, parser, bc::TEMPERATURE);
}

} // namespace fem::io::reader::commands
