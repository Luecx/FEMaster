/**
 * @file register_thermal_conditions.cpp
 * @brief Registers direct and reusable named scalar thermal conditions.
 *
 * TEMPERATURE defines structural target-temperature fields. HEATFLUX and
 * CONVECTION, RADIATION, CFLUX, DSFLUX and SFILM form thermal histories or named
 * collector definitions for heat-transfer analyses.
 * OP=NEW on TEMPERATURE resets only the current step's target field.
 *
 * Thermal boundary conditions are distinct from structural predefined fields.
 *
 * @see bc::HeatFlux
 * @see bc::Convection
 * @see bc::ConditionState
 *
 * @author Finn Eggers
 * @date 07.10.2026
 */

#include "register_functions.h"
#include "../parser.h"
#include "../../dsl/registry.h"
#include "../../../bc/thermal/convection.h"
#include "../../../bc/thermal/radiation.h"
#include "../../../bc/thermal/concentrated_heat_flux.h"
#include "../../../bc/thermal/heat_flux.h"
#include "../../../core/logging.h"
#include "../../../model/model.h"

#include <cmath>
#include <memory>
#include <string>
#include <utility>

namespace fem::io::reader::commands {

namespace {

// Named definitions append to reusable storage; only unnamed commands modify
// direct history. Reset the command-local pointer on every occurrence.
bc::ThermalCollector::Ptr thermal_collector(Parser& parser, const dsl::Keys& keys,
                                            bc::ConditionFamily family) {
    const auto name = keys.raw("THERMAL_COLLECTOR");
    if (!name.empty()) {
        auto collector = parser.model()._data->thermal_cols.activate(name);
        logging::error(collector != nullptr, "Thermal collector ", name, " is not initialized");
        return collector;
    }
    if (keys.raw("OP") == "NEW") parser.conditions().clear(family);
    return nullptr;
}

void store_thermal_condition(Parser& parser, const bc::ThermalCollector::Ptr& collector,
                             bc::ConditionFamily family, const std::string& identifier,
                             bc::Condition::Ptr condition) {
    if (collector) collector->add(std::move(condition));
    else parser.conditions().modify(family, identifier, {std::move(condition)});
}

} // namespace

/**
 * Registers structural temperatures and independent thermal input histories.
 *
 * TEMPERATURE writes nodal structural target fields. Surface heat flux,
 * concentrated nodal power and convection retain separate thermal histories.
 *
 * @param registry Registry receiving the thermal command grammar.
 * @param parser Parser exposing the authoritative model state.
 */
void register_thermal_conditions(fem::io::dsl::Registry& registry, Parser& parser) {
    namespace dsl = fem::io::dsl;

    // Concentrated nodal power has independent OP=NEW/MOD history so changing
    // surface fluxes cannot remove or replace concentrated heat input.
    registry.command("CFLUX", [&](dsl::Command& command) {
        command.allow_if(dsl::Condition::parent_is({"ROOT", "ASSEMBLY", "LOADCASE", "HEATTRANSFER"}));
        command.doc("Prescribe concentrated nodal heat flow: TARGET, 11, POWER; positive into the body.");
        auto amplitude = std::make_shared<bc::Amplitude::Ptr>(nullptr);
        auto collector = std::make_shared<bc::ThermalCollector::Ptr>(nullptr);
        command.keyword(dsl::KeywordSpec::make()
            .key("OP").optional("MOD").allowed({"MOD", "NEW"})
            .key("THERMAL_COLLECTOR").optional().alternative("THERMAL COLLECTOR").alternative("THERMALCOLLECTOR").alternative("NAME")
            .key("AMPLITUDE").optional()
        );
        command.on_enter([&parser, amplitude, collector](const dsl::Keys& keys) {
            // Resolve shared history before updating the active CFLUX family
            const auto* active = parser.active_loadcase();
            const auto& data   = *parser.model()._data;
            const auto  name   = keys.raw("AMPLITUDE");
            logging::error(active == nullptr || active->type_name() == "STEADYHEATTRANSFER",
                "CFLUX: requires a heat-transfer analysis");
            logging::error(name.empty() || data.amplitudes.has(name),
                "CFLUX: amplitude ", name, " does not exist");
            *amplitude = name.empty() ? nullptr : data.amplitudes.get(name);
            *collector = thermal_collector(parser, keys, bc::CFLUX);
        });
        command.variant(dsl::Variant::make()
            .segment(dsl::Segment::make()
                .range(dsl::LineRange{}.min(1))
                .pattern(dsl::Pattern::make()
                    .one<std::string>().name("TARGET").desc("Node or compiled node set")
                    .one<Index>().name("DOF").desc("Temperature degree of freedom 11")
                    .one<Precision>().name("POWER").desc("Power per target node")
                )
                .bind([&parser, amplitude, collector](const std::string& target, Index dof, Precision power) {
                    // Preserve target identity for replacement across steps
                    logging::error(dof == 11,
                        "CFLUX: only temperature DOF 11 is supported");
                    logging::error(std::isfinite(power),
                        "CFLUX: prescribed power must be finite");
                    auto& model = parser.model();
                    auto  flux  = std::make_shared<bc::ConcentratedHeatFlux>();
                    flux->region_    = model.resolve_node_region(target);
                    flux->power_     = power;
                    flux->amplitude_ = *amplitude;
                    const std::string identifier =
                        (model._data->node_sets.has(target) ? "NSET:" : "NODE:") + target;
                    store_thermal_condition(parser, *collector, bc::CFLUX, identifier, std::move(flux));
                })
            )
        );
        command.variant(dsl::Variant::make().when(dsl::Condition::key_equals("OP", "NEW")));
    });

    // Predefined temperatures are structural field values, not constraints on
    // thermal DOFs. Heat-transfer Dirichlet conditions remain separate.
    registry.command("TEMPERATURE", [&](dsl::Command& command) {
        command.allow_if(dsl::Condition::parent_is({"LOADCASE", "STATIC"}));
        command.doc("Set absolute nodal target temperatures for a structural static step.");
        command.keyword(dsl::KeywordSpec::make()
            .key("OP").optional("MOD").allowed({"MOD", "NEW"})
        );
        command.on_enter([&parser](const dsl::Keys& keys) {
            auto* active = parser.active_loadcase();
            logging::error(active != nullptr &&
                           (active->type_name() == "LINEARSTATIC" ||
                            active->type_name() == "NONLINEARSTATIC"),
                "TEMPERATURE: requires a structural static analysis");
            if (keys.raw("OP") == "NEW") {
                auto& data = *parser.model()._data;
                const auto& base = active->resume
                    ? data.state.temperature : data.temperature_reference;
                data.temperature_target = base
                    ? std::make_shared<model::Field>(*base) : nullptr;
            }
        });
        command.variant(dsl::Variant::make()
            .segment(dsl::Segment::make()
                .range(dsl::LineRange{}.min(1))
                .pattern(dsl::Pattern::make()
                    .one<std::string>().name("TARGET").desc("Compiled node set or scalar node reference")
                    .one<Precision>().name("TEMPERATURE").desc("Absolute target temperature")
                )
                .bind([&parser](const std::string& target, Precision value) {
                    logging::error(std::isfinite(value),
                        "TEMPERATURE: prescribed value must be finite");
                    auto& data = *parser.model()._data;
                    if (!data.temperature_target) {
                        data.temperature_target = std::make_shared<model::Field>(
                            "TEMPERATURE_TARGET", model::FieldDomain::NODE,
                            data.field_rows(model::FieldDomain::NODE), 1);
                        data.temperature_target->fill_nan();
                    }
                    const auto region = parser.model().resolve_node_region(target);
                    for (const Index id : region->data()) {
                        logging::error(id >= 0 && id < data.temperature_target->rows(),
                            "TEMPERATURE: node index out of bounds: ", id);
                        (*data.temperature_target)(id, 0) = value;
                    }
                })
            )
        );

        // Empty OP=NEW blocks reset this step's target to its starting field.
        command.variant(dsl::Variant::make()
            .when(dsl::Condition::key_equals("OP", "NEW"))
        );
    });

    // Prescribed heat density supplies the scalar thermal right-hand side
    registry.command("HEATFLUX", [&](dsl::Command& command) {
        command.allow_if(dsl::Condition::parent_is({"ROOT", "ASSEMBLY", "LOADCASE", "STATIC", "FREQUENCY", "BUCKLE", "DYNAMIC", "STEADYSTATEDYNAMICS", "HEATTRANSFER"}));
        command.doc("Prescribe surface heat input per unit reference area.");
        auto amplitude = std::make_shared<bc::Amplitude::Ptr>(nullptr);
        auto collector = std::make_shared<bc::ThermalCollector::Ptr>(nullptr);
        command.keyword(dsl::KeywordSpec::make()
            .key("OP").optional("MOD").allowed({"MOD", "NEW"})
            .key("THERMAL_COLLECTOR").optional().alternative("THERMAL COLLECTOR").alternative("THERMALCOLLECTOR").alternative("NAME")
            .key("AMPLITUDE").optional()
        );
        command.on_enter([&parser, amplitude, collector](const dsl::Keys& keys) {
            // Resolve the optional scalar history before modifying active definitions
            auto& data = *parser.model()._data;
            const std::string name = keys.raw("AMPLITUDE");
            logging::error(name.empty() || data.amplitudes.has(name),
                "HEATFLUX: amplitude ", name, " does not exist");
            amplitude->reset();
            if (!name.empty()) {
                *amplitude = data.amplitudes.get(name);
            }
            *collector = thermal_collector(parser, keys, bc::HEAT_FLUX);
        });
        command.variant(dsl::Variant::make()
            .segment(dsl::Segment::make()
                .range(dsl::LineRange{}.min(1))
                .pattern(dsl::Pattern::make()
                    .one<std::string>().name("TARGET").desc("Compiled surface set or scalar surface reference")
                    .one<Precision>().name("HEAT_FLUX").desc("Heat density positive into the thermal balance")
                )
                .bind([&parser, amplitude, collector](const std::string& target, Precision value) {
                    // Keep nominal heat input and shared amplitude for later assembly
                    auto heat_flux = std::make_shared<bc::HeatFlux>();
                    heat_flux->region_    = parser.model().resolve_surface_region(target);
                    heat_flux->heat_flux_ = value;
                    heat_flux->amplitude_ = *amplitude;
                    store_thermal_condition(parser, *collector, bc::HEAT_FLUX, "SURFACE:" + target, std::move(heat_flux));
                })
            )
        );

        // Empty OP=NEW blocks are valid resets; on_enter handles the history update.
        command.variant(fem::io::dsl::Variant::make()
            .when(fem::io::dsl::Condition::key_equals("OP", "NEW"))
        );
    });

    // Newton cooling contributes both the ambient source and the film operator
    registry.command("CONVECTION", [&](dsl::Command& command) {
        command.allow_if(dsl::Condition::parent_is({"ROOT", "ASSEMBLY", "LOADCASE", "STATIC", "FREQUENCY", "BUCKLE", "DYNAMIC", "STEADYSTATEDYNAMICS", "HEATTRANSFER"}));
        command.doc("Define surface convection by film coefficient and ambient temperature.");
        auto amplitude = std::make_shared<bc::Amplitude::Ptr>(nullptr);
        auto collector = std::make_shared<bc::ThermalCollector::Ptr>(nullptr);
        command.keyword(dsl::KeywordSpec::make()
            .key("OP").optional("MOD").allowed({"MOD", "NEW"})
            .key("THERMAL_COLLECTOR").optional().alternative("THERMAL COLLECTOR").alternative("THERMALCOLLECTOR").alternative("NAME")
            .key("AMPLITUDE").optional()
        );
        command.on_enter([&parser, amplitude, collector](const dsl::Keys& keys) {
            // Amplitude scales h; the prescribed ambient temperature stays absolute
            auto& data = *parser.model()._data;
            const std::string name = keys.raw("AMPLITUDE");
            logging::error(name.empty() || data.amplitudes.has(name),
                "CONVECTION: amplitude ", name, " does not exist");
            amplitude->reset();
            if (!name.empty()) {
                *amplitude = data.amplitudes.get(name);
            }
            *collector = thermal_collector(parser, keys, bc::CONVECTION);
        });
        command.variant(dsl::Variant::make()
            .segment(dsl::Segment::make()
                .range(dsl::LineRange{}.min(1))
                .pattern(dsl::Pattern::make()
                    .one<std::string>().name("TARGET").desc("Compiled surface set or scalar surface reference")
                    .one<Precision>().name("FILM_COEFFICIENT").desc("Non-negative Newton cooling coefficient")
                    .one<Precision>().name("AMBIENT_TEMPERATURE").desc("Absolute ambient temperature")
                )
                .bind([&parser, amplitude, collector](const std::string& target, Precision film, Precision ambient) {
                    // Replace the surface cooling prescription within its own family
                    auto convection = std::make_shared<bc::Convection>();
                    convection->region_              = parser.model().resolve_surface_region(target);
                    convection->film_coefficient_    = film;
                    convection->ambient_temperature_ = ambient;
                    convection->amplitude_            = *amplitude;
                    store_thermal_condition(parser, *collector, bc::CONVECTION, "SURFACE:" + target, std::move(convection));
                })
            )
        );

        // Empty OP=NEW blocks are valid resets; on_enter handles the history update.
        command.variant(fem::io::dsl::Variant::make()
            .when(fem::io::dsl::Condition::key_equals("OP", "NEW"))
        );
    });

    // Stefan-Boltzmann radiation against an ambient environment in Kelvin
    registry.command("RADIATION", [&](dsl::Command& command) {
        command.allow_if(dsl::Condition::parent_is({"ROOT", "ASSEMBLY", "LOADCASE", "HEATTRANSFER"}));
        command.doc("Define surface radiation by emissivity and absolute ambient temperature.");
        auto amplitude = std::make_shared<bc::Amplitude::Ptr>(nullptr);
        auto collector = std::make_shared<bc::ThermalCollector::Ptr>(nullptr);
        auto sigma     = std::make_shared<Precision>(bc::Radiation::sigma_si);
        command.keyword(dsl::KeywordSpec::make()
            .key("OP").optional("MOD").allowed({"MOD", "NEW"})
            .key("THERMAL_COLLECTOR").optional().alternative("THERMAL COLLECTOR").alternative("THERMALCOLLECTOR").alternative("NAME")
            .key("AMPLITUDE").optional()
            .key("SIGMA").optional("5.670374419e-8")
        );
        command.on_enter([&parser, amplitude, collector, sigma](const dsl::Keys& keys) {
            // Amplitude scales epsilon * sigma; the ambient temperature stays absolute
            const auto*       active = parser.active_loadcase();
            auto&             data   = *parser.model()._data;
            const std::string name   = keys.raw("AMPLITUDE");
            *sigma = keys.get<Precision>("SIGMA");

            logging::error(active == nullptr || active->type_name() == "STEADYHEATTRANSFER",
                "RADIATION: requires a heat-transfer analysis");
            logging::error(name.empty() || data.amplitudes.has(name),
                "RADIATION: amplitude ", name, " does not exist");
            logging::error(std::isfinite(*sigma),
                "RADIATION: SIGMA must be finite");
            logging::error(*sigma > Precision(0),
                "RADIATION: SIGMA must be positive");

            amplitude->reset();
            if (!name.empty()) {
                *amplitude = data.amplitudes.get(name);
            }
            *collector = thermal_collector(parser, keys, bc::RADIATION);
        });
        command.variant(dsl::Variant::make()
            .segment(dsl::Segment::make()
                .range(dsl::LineRange{}.min(1))
                .pattern(dsl::Pattern::make()
                    .one<std::string>().name("TARGET").desc("Compiled surface set or scalar surface reference")
                    .one<Precision>().name("EMISSIVITY").desc("Surface emissivity in [0,1]")
                    .one<Precision>().name("AMBIENT_TEMPERATURE").desc("Absolute ambient temperature in Kelvin")
                )
                .bind([&parser, amplitude, collector, sigma](const std::string& target, Precision emissivity, Precision ambient) {
                    // Replace the surface radiation prescription within its own family
                    auto radiation = std::make_shared<bc::Radiation>();
                    radiation->region_              = parser.model().resolve_surface_region(target);
                    radiation->emissivity_          = emissivity;
                    radiation->ambient_temperature_ = ambient;
                    radiation->stefan_boltzmann_    = *sigma;
                    radiation->amplitude_           = *amplitude;

                    // Validate the parameters while the input line is known
                    radiation->coefficient(Precision(1));
                    store_thermal_condition(parser, *collector, bc::RADIATION, "SURFACE:" + target, std::move(radiation));
                })
            )
        );

        // Empty OP=NEW blocks are valid resets; on_enter handles the history update.
        command.variant(fem::io::dsl::Variant::make()
            .when(fem::io::dsl::Condition::key_equals("OP", "NEW"))
        );
    });

    // Abaqus surface heat flux: SURFACE, S, positive heat input per unit area
    registry.command("DSFLUX", [&](dsl::Command& command) {
        command.allow_if(dsl::Condition::parent_is({"ROOT", "ASSEMBLY", "LOADCASE", "HEATTRANSFER"}));
        command.doc("Abaqus uniform surface heat flux, mapped to the thermal HEAT_FLUX family.");
        auto amplitude = std::make_shared<bc::Amplitude::Ptr>(nullptr);
        auto collector = std::make_shared<bc::ThermalCollector::Ptr>(nullptr);
        command.keyword(dsl::KeywordSpec::make()
            .key("OP").optional("MOD").allowed({"MOD", "NEW"})
            .key("THERMAL_COLLECTOR").optional().alternative("THERMAL COLLECTOR").alternative("THERMALCOLLECTOR").alternative("NAME")
            .key("AMPLITUDE").optional()
        );
        command.on_enter([&parser, amplitude, collector](const dsl::Keys& keys) {
            const std::string name = keys.raw("AMPLITUDE");
            auto& data = *parser.model()._data;
            logging::error(name.empty() || data.amplitudes.has(name),
                "DSFLUX: amplitude ", name, " does not exist");
            *amplitude = name.empty() ? nullptr : data.amplitudes.get(name);
            *collector = thermal_collector(parser, keys, bc::HEAT_FLUX);
        });
        command.variant(dsl::Variant::make()
            .segment(dsl::Segment::make()
                .range(dsl::LineRange{}.min(1))
                .pattern(dsl::Pattern::make()
                    .one<std::string>().name("SURFACE").desc("Compiled surface set or surface reference")
                    .one<std::string>().name("TYPE").desc("Uniform surface flux label S")
                    .one<Precision>().name("FLUX").desc("Heat flux density into the body")
                )
                .bind([&parser, amplitude, collector](const std::string& target,
                                           const std::string& type, Precision value) {
                    logging::error(type == "S",
                        "DSFLUX supports only uniform surface heat flux label S");
                    logging::error(std::isfinite(value),
                        "DSFLUX requires a finite heat flux density");

                    auto flux = std::make_shared<bc::HeatFlux>();
                    flux->region_    = parser.model().resolve_surface_region(target);
                    flux->heat_flux_ = value;
                    flux->amplitude_ = *amplitude;
                    store_thermal_condition(parser, *collector, bc::HEAT_FLUX, "SURFACE:" + target, std::move(flux));
                })
            )
        );
        command.variant(dsl::Variant::make()
            .when(dsl::Condition::key_equals("OP", "NEW"))
        );
    });

    // Abaqus surface-based film: SURFACE, F, sink temperature, film coefficient
    registry.command("SFILM", [&](dsl::Command& command) {
        command.allow_if(dsl::Condition::parent_is({"ROOT", "ASSEMBLY", "LOADCASE", "HEATTRANSFER"}));
        command.doc("Abaqus uniform surface film, mapped to the thermal CONVECTION family.");
        auto amplitude = std::make_shared<bc::Amplitude::Ptr>(nullptr);
        auto collector = std::make_shared<bc::ThermalCollector::Ptr>(nullptr);
        command.keyword(dsl::KeywordSpec::make()
            .key("OP").optional("MOD").allowed({"MOD", "NEW"})
            .key("THERMAL_COLLECTOR").optional().alternative("THERMAL COLLECTOR").alternative("THERMALCOLLECTOR").alternative("NAME")
            .key("FILMAMPLITUDE").optional()
        );
        command.on_enter([&parser, amplitude, collector](const dsl::Keys& keys) {
            const std::string name = keys.raw("FILMAMPLITUDE");
            auto& data = *parser.model()._data;
            logging::error(name.empty() || data.amplitudes.has(name),
                "SFILM: film amplitude ", name, " does not exist");
            *amplitude = name.empty() ? nullptr : data.amplitudes.get(name);
            *collector = thermal_collector(parser, keys, bc::CONVECTION);
        });
        command.variant(dsl::Variant::make()
            .segment(dsl::Segment::make()
                .range(dsl::LineRange{}.min(1))
                .pattern(dsl::Pattern::make()
                    .one<std::string>().name("SURFACE").desc("Compiled surface set or surface reference")
                    .one<std::string>().name("TYPE").desc("Uniform film label F")
                    .one<Precision>().name("SINK").desc("Absolute ambient temperature")
                    .one<Precision>().name("FILM").desc("Film coefficient")
                )
                .bind([&parser, amplitude, collector](const std::string& target,
                                           const std::string& type,
                                           Precision ambient, Precision film) {
                    logging::error(type == "F",
                        "SFILM supports only uniform film label F");
                    logging::error(std::isfinite(ambient) && std::isfinite(film) && film >= Precision(0),
                        "SFILM requires finite sink temperature and nonnegative film coefficient");

                    auto convection = std::make_shared<bc::Convection>();
                    convection->region_              = parser.model().resolve_surface_region(target);
                    convection->film_coefficient_    = film;
                    convection->ambient_temperature_ = ambient;
                    convection->amplitude_            = *amplitude;
                    store_thermal_condition(parser, *collector, bc::CONVECTION, "SURFACE:" + target, std::move(convection));
                })
            )
        );
        command.variant(dsl::Variant::make()
            .when(dsl::Condition::key_equals("OP", "NEW"))
        );
    });
}

} // namespace fem::io::reader::commands
