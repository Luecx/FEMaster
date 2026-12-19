/**
 * @file register_step.cpp
 * @brief Registers the supported Abaqus analysis step and procedure syntax.
 *
 * The Abaqus reader executes analysis `*STEP` blocks in deck order. Procedure
 * cards map directly to FEMaster load-case classes. Direct BOUNDARY, CLOAD,
 * DLOAD and DSLOAD definitions update ModelData's persistent condition history.
 * END STEP executes the analysis against this current state; named LOADS and
 * SUPPORTS selections remain independent and are initialized at STEP entry.
 *
 * Supported procedures include static load control, Riks arc-length analysis,
 * linear static perturbation, eigenfrequency extraction, linear buckling, direct
 * implicit transient dynamics, direct steady-state harmonic response and
 * stationary uncoupled heat transfer. Abaqus/CalculiX field-output requests
 * are handled by the shared output
 * request registration and resolved by each load case at write time.
 *
 * @see loadcase::LinearStatic
 * @see loadcase::NonlinearStatic
 * @see loadcase::LinearEigenfrequency
 * @see loadcase::LinearBuckling
 * @see loadcase::Transient
 * @see loadcase::LinearHarmonic
 * @see loadcase::SteadyStateHeatTransfer
 *
 * @author Finn Eggers
 * @date 17.08.2026
 */

#include "../commands/register_functions.h"
#include "../../dsl/registry.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <string>

#include "../parser.h"
#include "../../dsl/condition.h"
#include "../../dsl/keyword.h"
#include "../../../core/logging.h"
#include "../../../loadcase/linear_buckling.h"
#include "../../../loadcase/linear_eigenfreq.h"
#include "../../../loadcase/linear_harmonic.h"
#include "../../../loadcase/linear_static.h"
#include "../../../loadcase/linear_transient.h"
#include "../../../loadcase/nonlinear_static.h"
#include "../../../loadcase/steady_state_heat_transfer.h"
#include "../../../model/model.h"

namespace fem::io::reader::commands {

/**
 * Registers the supported Abaqus analysis steps and their procedures.
 *
 * STEP stores the current procedure controls. Exactly one supported procedure
 * card must appear before direct structural conditions. Direct definitions mutate
 * LoadCase::target_conditions; LOADS and SUPPORTS activate reusable collector entries
 * in that same manager.
 *
 * END STEP executes the active analysis immediately. Omitted direct condition
 * keywords in a subsequent step leave their persistent history unchanged, while
 * collector-derived activations are rebuilt by that step's DSL commands.
 *
 * @param registry DSL registry for the Abaqus dialect.
 * @param parser Abaqus parser owning the active step and load-case state.
 */
void register_step(fem::io::dsl::Registry& registry, Parser& parser) {
    // ---------------------------------------------------------------------
    // STEP block
    // ---------------------------------------------------------------------
    registry.command("STEP", [&](fem::io::dsl::Command& command) {
        command.allow_if(fem::io::dsl::Condition::parent_is("ROOT"));
        command.doc("Begin an Abaqus analysis step.");

        command.keyword(
            fem::io::dsl::KeywordSpec::make()
                .key("NAME").optional().doc("Optional Abaqus step name")
                .key("NLGEOM").optional().allowed({"", "YES", "NO", "OFF"})
                    .doc("Enable geometric nonlinearity when present without a value or set to YES")
                .key("INC").optional("100").doc("Maximum number of increments")
                .key("RESUME").optional("YES").allowed({"YES", "NO"})
                    .doc("Continue the preceding converged state; YES by default")
                .flag("PERTURBATION").doc("Linear perturbation procedure")
        );

        command.on_enter([&parser](const fem::io::dsl::Keys& keys) {
            auto& state = parser.step_state();
            logging::error(!state.step_active && !parser.active_loadcase(),
                "Nested or unfinished Abaqus STEP blocks are not supported");

            logging::error(!keys.has("AMPLITUDE"),
                "STEP: AMPLITUDE is not supported; loads are ramped by default");

            const Index max_increments = keys.get<Index>("INC");
            logging::error(max_increments > 0,
                "STEP requires INC > 0");

            // Store the normalized step controls. A bare NLGEOM key and
            // NLGEOM=YES enable geometric nonlinearity; NO and OFF disable it.
            state.step_active    = true;
            state.max_increments = max_increments;
            state.nlgeom         = keys.has("NLGEOM") && keys.get<bool>("NLGEOM");
            state.perturbation   = keys.has("PERTURBATION");
            state.resume         = keys.get<bool>("RESUME");
            state.step_period    = Precision(1);

            // The procedure card creates the concrete analysis and clears only
            // previous collector-derived activations. Direct
            // condition history remains persistent until explicitly modified.
        });

        command.on_exit([&parser](const fem::io::dsl::Keys&) {
            logging::error(!parser.step_state().step_active,
                "Abaqus STEP is missing *END STEP");
        });

        command.variant(fem::io::dsl::Variant::make());
    });

    // ---------------------------------------------------------------------
    // Static, perturbation and Riks procedures
    // ---------------------------------------------------------------------
    registry.command("STATIC", [&](fem::io::dsl::Command& command) {
        command.allow_if(fem::io::dsl::Condition::parent_is("STEP"));
        command.doc("Map Abaqus static, perturbation or Riks analysis to FEMaster static analysis.");

        command.keyword(
            fem::io::dsl::KeywordSpec::make()
                .flag("RIKS").doc("Select arc-length path following")
                .flag("DIRECT").doc("Use a fixed nonlinear load increment")
        );

        command.on_enter([&parser](const fem::io::dsl::Keys& keys) {
            auto& state = parser.step_state();
            logging::error(state.step_active && !parser.active_loadcase(),
                "STEP must contain exactly one supported procedure card");

            const bool riks   = keys.has("RIKS");
            const bool direct = keys.has("DIRECT");
            logging::error(!(riks && state.perturbation),
                "STATIC, RIKS cannot be used in a PERTURBATION step");

            if (!state.perturbation && (riks || state.nlgeom)) {
                auto loadcase = std::make_unique<loadcase::NonlinearStatic>();

                loadcase->max_increments      = state.max_increments;
                loadcase->initial_increment   = Precision(1);
                loadcase->minimum_increment   = Precision(1e-5);
                loadcase->maximum_increment   = riks
                    ? std::numeric_limits<Precision>::max()
                    : Precision(1);
                loadcase->adaptive_increments = !direct;
                loadcase->control = riks
                    ? loadcase::NonlinearControl::ArcLength
                    : loadcase::NonlinearControl::LoadControl;
                parser.begin_loadcase(std::move(loadcase));
            } else {
                auto loadcase = std::make_unique<loadcase::LinearStatic>();

                parser.begin_loadcase(std::move(loadcase));
            }
        });

        // Riks arc-length increment controls
        command.variant(fem::io::dsl::Variant::make()
            .when(fem::io::dsl::Condition::key_present("RIKS"))
            .segment(fem::io::dsl::Segment::make()
                .range(fem::io::dsl::LineRange{}.min(0).max(1))
                .pattern(fem::io::dsl::Pattern::make()
                    .fixed<Precision, 8>().name("DATA")
                        .desc("Riks arc-length controls")
                        .on_missing(std::numeric_limits<Precision>::quiet_NaN())
                        .on_empty  (std::numeric_limits<Precision>::quiet_NaN())
                )
                .bind([&parser](const std::array<Precision, 8>& data) {
                    auto* active_loadcase = parser.active_loadcase();
                    auto* loadcase = active_loadcase != nullptr ? active_loadcase->as<loadcase::NonlinearStatic>() : nullptr;
                    logging::error(loadcase != nullptr,
                        "STATIC, RIKS did not create a nonlinear load case");
                    logging::error(std::isnan(data[4]) && std::isnan(data[5])
                                && std::isnan(data[6]) && std::isnan(data[7]),
                        "STATIC, RIKS termination by LPF/displacement is not supported");

                    const Precision period = std::isnan(data[1]) || data[1] == Precision(0)
                        ? Precision(1) : data[1];
                    const Precision initial = std::isnan(data[0]) || data[0] == Precision(0)
                        ? period : data[0];
                    const Precision minimum = std::isnan(data[2]) || data[2] == Precision(0)
                        ? std::min(initial, Precision(1e-5) * period) : data[2];
                    const bool maximum_omitted = std::isnan(data[3]) || data[3] == Precision(0);

                    parser.step_state().step_period = period;
                    loadcase->step_period = period;
                    loadcase->initial_increment = initial / period;
                    loadcase->minimum_increment = minimum / period;
                    loadcase->maximum_increment = maximum_omitted
                        ? std::numeric_limits<Precision>::max()
                        : data[3] / period;
                })
            )
        );

        // Static time and increment controls
        command.variant(fem::io::dsl::Variant::make()
            .when(fem::io::dsl::Condition::negate(
                fem::io::dsl::Condition::key_present("RIKS")
            ))
            .segment(fem::io::dsl::Segment::make()
                .range(fem::io::dsl::LineRange{}.min(0).max(1))
                .pattern(fem::io::dsl::Pattern::make()
                    .fixed<Precision, 4>().name("DATA")
                        .desc("Static time-increment controls")
                        .on_missing(std::numeric_limits<Precision>::quiet_NaN())
                        .on_empty  (std::numeric_limits<Precision>::quiet_NaN())
                )
                .bind([&parser](const std::array<Precision, 4>& data) {
                    if (parser.step_state().perturbation) {
                        for (const Precision value : data) {
                            logging::error(std::isnan(value),
                                "STATIC in a PERTURBATION step does not accept general-step increment data");
                        }
                        return;
                    }

                    const Precision period = std::isnan(data[1]) || data[1] == Precision(0)
                        ? Precision(1) : data[1];
                    const Precision initial = std::isnan(data[0]) || data[0] == Precision(0)
                        ? period : data[0];
                    const Precision minimum = std::isnan(data[2]) || data[2] == Precision(0)
                        ? std::min(initial, Precision(1e-5) * period) : data[2];
                    const Precision maximum = std::isnan(data[3]) || data[3] == Precision(0)
                        ? period : data[3];

                    parser.step_state().step_period = period;
                    auto* active_loadcase = parser.active_loadcase();
                    if (auto* loadcase = active_loadcase != nullptr ? active_loadcase->as<loadcase::LinearStatic>() : nullptr) {
                        loadcase->step_period = period;
                    }
                    if (auto* loadcase = active_loadcase != nullptr ? active_loadcase->as<loadcase::NonlinearStatic>() : nullptr) {
                        loadcase->step_period = period;
                        loadcase->initial_increment = initial / period;
                        loadcase->minimum_increment = minimum / period;
                        loadcase->maximum_increment = maximum / period;
                    }
                })
            )
        );
    });

    // ---------------------------------------------------------------------
    // Uncoupled stationary heat transfer
    // ---------------------------------------------------------------------
    registry.command("HEATTRANSFER", [&](fem::io::dsl::Command& command) {
        command.allow_if(fem::io::dsl::Condition::parent_is("STEP"));
        command.doc("Solve linear, uncoupled stationary conduction with Abaqus HEAT TRANSFER syntax.");

        command.keyword(fem::io::dsl::KeywordSpec::make()
            .flag("STEADYSTATE").doc("Required; transient heat transfer is not yet supported")
        );

        command.on_enter([&parser](const fem::io::dsl::Keys& keys) {
            const auto& state = parser.step_state();
            logging::error(state.step_active && !parser.active_loadcase(),
                "STEP must contain exactly one supported procedure card");
            logging::error(keys.has("STEADYSTATE"),
                "HEAT TRANSFER currently supports only STEADY STATE");
            logging::error(!state.nlgeom && !state.perturbation,
                "HEAT TRANSFER does not support NLGEOM or PERTURBATION");

            parser.begin_loadcase(std::make_unique<loadcase::SteadyStateHeatTransfer>());
        });

        // Accept Abaqus increment data but solve only the final stationary state.
        // The step period controls end-of-step thermal load amplitudes.
        command.variant(fem::io::dsl::Variant::make()
            .segment(fem::io::dsl::Segment::make()
                .range(fem::io::dsl::LineRange{}.min(0).max(1))
                .pattern(fem::io::dsl::Pattern::make()
                    .fixed<Precision, 5>().name("DATA")
                        .desc("Initial increment, period, minimum, maximum, optional convergence rate")
                        .on_missing(std::numeric_limits<Precision>::quiet_NaN())
                        .on_empty  (std::numeric_limits<Precision>::quiet_NaN())
                )
                .bind([&parser](const std::array<Precision, 5>& data) {
                    const Precision period = std::isnan(data[1]) ? Precision(1) : data[1];
                    logging::error(std::isfinite(period) && period > Precision(0),
                        "HEAT TRANSFER requires a positive step period");
                    logging::error(std::isnan(data[0]) || (std::isfinite(data[0]) && data[0] > Precision(0)),
                        "HEAT TRANSFER requires a positive initial increment");
                    logging::error(std::isnan(data[4]),
                        "HEAT TRANSFER steady state does not use a temperature change-rate criterion");

                    parser.step_state().step_period = period;
                    auto* active = parser.active_loadcase();
                    auto* thermal = active != nullptr ? active->as<loadcase::SteadyStateHeatTransfer>() : nullptr;
                    logging::error(thermal != nullptr,
                        "HEAT TRANSFER did not create a thermal load case");
                    thermal->step_period = period;
                })
            )
        );
    });

    // ---------------------------------------------------------------------
    // Natural-frequency extraction
    // ---------------------------------------------------------------------
    registry.command("FREQUENCY", [&](fem::io::dsl::Command& command) {
        command.allow_if(fem::io::dsl::Condition::parent_is("STEP"));
        command.doc("Map Abaqus frequency extraction to FEMaster eigenfrequency analysis.");

        command.keyword(
            fem::io::dsl::KeywordSpec::make()
                .key("EIGENSOLVER").optional("LANCZOS").allowed({"LANCZOS", "SUBSPACE"})
                    .doc("Accepted label; FEMaster selects its own backend")
        );

        command.on_enter([&parser](const fem::io::dsl::Keys&) {
            logging::error(parser.step_state().step_active && !parser.active_loadcase(),
                "STEP must contain exactly one supported procedure card");

            auto loadcase = std::make_unique<loadcase::LinearEigenfrequency>();

            parser.begin_loadcase(std::move(loadcase));
        });

        command.variant(fem::io::dsl::Variant::make()
            .segment(fem::io::dsl::Segment::make()
                .range(fem::io::dsl::LineRange{}.min(1).max(1))
                .pattern(fem::io::dsl::Pattern::make()
                    .one<Index>().name("NUM").desc("Maximum number of eigenvalues; blank for all in range")
                        .on_empty(Index(-1)).on_missing(Index(-1))
                    .fixed<Precision, 5>().name("REST").desc("Minimum and maximum frequency; remaining spectral controls unused")
                        .on_missing(std::numeric_limits<Precision>::quiet_NaN())
                        .on_empty  (std::numeric_limits<Precision>::quiet_NaN())
                )
                .bind([&parser](Index count, const std::array<Precision, 5>& rest) {
                    const Precision f_min = rest[0], f_max = rest[1];
                    const bool has_min = std::isfinite(f_min) && f_min > Precision(0);
                    const bool has_max = std::isfinite(f_max);
                    logging::error((std::isnan(f_min) || std::isfinite(f_min)) &&
                                   (std::isnan(f_max) || std::isfinite(f_max)),
                        "FREQUENCY bounds must be finite");
                    logging::error(count > 0 || (count == -1 && has_max),
                        "FREQUENCY requires a positive eigenvalue count or a finite maximum frequency");
                    logging::error(!has_max || f_max > (has_min ? f_min : Precision(0)),
                        "FREQUENCY maximum frequency must exceed the minimum and zero");

                    auto* active_loadcase = parser.active_loadcase();
                    auto* loadcase = active_loadcase != nullptr ? active_loadcase->as<loadcase::LinearEigenfrequency>() : nullptr;
                    logging::error(loadcase != nullptr, "FREQUENCY did not create an eigenfrequency load case");
                    loadcase->num_eigenvalues = count == -1 ? 0 : count;
                    loadcase->use_eigenvalue_range = has_min || has_max;
                    loadcase->inclusive_range = true;

                    const Precision two_pi = Precision(2) * Precision(std::acos(-1.0));
                    if (has_min) {
                        loadcase->min_eigenvalue = (two_pi * f_min) * (two_pi * f_min);
                        logging::error(std::isfinite(loadcase->min_eigenvalue) && loadcase->min_eigenvalue > 0,
                            "FREQUENCY minimum eigenvalue is outside the representable range");
                    }
                    if (has_max) {
                        loadcase->max_eigenvalue = (two_pi * f_max) * (two_pi * f_max);
                        logging::error(std::isfinite(loadcase->max_eigenvalue) && loadcase->max_eigenvalue > 0,
                            "FREQUENCY maximum eigenvalue is outside the representable range");
                    }
                    logging::error(!has_min || !has_max || loadcase->min_eigenvalue < loadcase->max_eigenvalue,
                        "FREQUENCY eigenvalue bounds must remain distinct after conversion");
                })
            )
        );
    });

    // ---------------------------------------------------------------------
    // Linear eigenvalue buckling
    // ---------------------------------------------------------------------
    registry.command("BUCKLE", [&](fem::io::dsl::Command& command) {
        command.allow_if(fem::io::dsl::Condition::parent_is("STEP"));
        command.doc("Map Abaqus eigenvalue buckling to FEMaster linear buckling analysis.");

        command.keyword(
            fem::io::dsl::KeywordSpec::make()
                .key("EIGENSOLVER").optional("SUBSPACE").allowed({"LANCZOS", "SUBSPACE"})
                    .doc("Accepted label; FEMaster selects its own backend")
        );

        command.on_enter([&parser](const fem::io::dsl::Keys&) {
            logging::error(parser.step_state().step_active && !parser.active_loadcase(),
                "STEP must contain exactly one supported procedure card");

            auto loadcase = std::make_unique<loadcase::LinearBuckling>();

            parser.begin_loadcase(std::move(loadcase));
        });

        command.variant(fem::io::dsl::Variant::make()
            .segment(fem::io::dsl::Segment::make()
                .range(fem::io::dsl::LineRange{}.min(1).max(1))
                .pattern(fem::io::dsl::Pattern::make()
                    .one<Index>().name("NUM").desc("Number of buckling eigenvalues")
                    .fixed<Precision, 4>().name("REST").desc("Unused Abaqus buckling controls")
                        .on_missing(std::numeric_limits<Precision>::quiet_NaN())
                        .on_empty  (std::numeric_limits<Precision>::quiet_NaN())
                )
                .bind([&parser](Index count, const std::array<Precision, 4>&) {
                    logging::error(count > 0,
                        "BUCKLE requires a positive eigenvalue count");
                    auto* active_loadcase = parser.active_loadcase();
                    auto* loadcase = active_loadcase != nullptr ? active_loadcase->as<loadcase::LinearBuckling>() : nullptr;
                    loadcase->num_eigenvalues = count;
                })
            )
        );
    });

    // ---------------------------------------------------------------------
    // Direct implicit transient dynamics
    // ---------------------------------------------------------------------
    registry.command("DYNAMIC", [&](fem::io::dsl::Command& command) {
        command.allow_if(fem::io::dsl::Condition::parent_is("STEP"));
        command.doc("Map Abaqus DYNAMIC, DIRECT to FEMaster linear Newmark analysis.");

        command.keyword(
            fem::io::dsl::KeywordSpec::make()
                .flag("DIRECT").doc("Required fixed-increment Abaqus dynamics mode")
        );

        command.on_enter([&parser](const fem::io::dsl::Keys& keys) {
            auto& state = parser.step_state();
            logging::error(state.step_active && !parser.active_loadcase(),
                "STEP must contain exactly one supported procedure card");
            logging::error(keys.has("DIRECT"),
                "Only DYNAMIC, DIRECT is supported because FEMaster transient analysis uses a fixed time increment");
            logging::error(!state.nlgeom,
                "DYNAMIC with NLGEOM is not supported by FEMaster's linear transient solver");
            logging::error(!state.perturbation,
                "DYNAMIC is not supported in a PERTURBATION step");

            auto loadcase = std::make_unique<loadcase::Transient>();

            parser.begin_loadcase(std::move(loadcase));
        });

        command.variant(fem::io::dsl::Variant::make()
            .segment(fem::io::dsl::Segment::make()
                .range(fem::io::dsl::LineRange{}.min(1).max(1))
                .pattern(fem::io::dsl::Pattern::make()
                    .fixed<Precision, 4>().name("DATA")
                        .desc("Fixed increment, period, unused minimum, unused maximum")
                        .on_missing(std::numeric_limits<Precision>::quiet_NaN())
                        .on_empty  (std::numeric_limits<Precision>::quiet_NaN())
                )
                .bind([&parser](const std::array<Precision, 4>& data) {
                    logging::error(!std::isnan(data[0]) && data[0] > Precision(0)
                                && !std::isnan(data[1]) && data[1] > Precision(0),
                        "DYNAMIC, DIRECT requires positive increment and step period");

                    auto* active_loadcase = parser.active_loadcase();
                    auto* loadcase = active_loadcase != nullptr ? active_loadcase->as<loadcase::Transient>() : nullptr;
                    loadcase->dt      = data[0];
                    loadcase->t_start = Precision(0);
                    loadcase->t_end   = data[1];
                    parser.step_state().step_period = data[1];
                })
            )
        );
    });

    // ---------------------------------------------------------------------
    // Direct steady-state harmonic dynamics
    // ---------------------------------------------------------------------
    registry.command("STEADYSTATEDYNAMICS", [&](fem::io::dsl::Command& command) {
        command.allow_if(fem::io::dsl::Condition::parent_is("STEP"));
        command.doc("Map direct Abaqus steady-state dynamics to FEMaster harmonic response.");

        auto frequency_scale = std::make_shared<std::string>();

        command.keyword(
            fem::io::dsl::KeywordSpec::make()
                .flag("DIRECT").doc("Require direct physical-DOF harmonic analysis")
                .key("INTERVAL").optional("RANGE").allowed({"RANGE"})
                    .doc("Only direct frequency ranges are supported")
                .key("FREQUENCYSCALE").optional("LOGARITHMIC").allowed({"LOGARITHMIC", "LINEAR"})
                    .doc("Frequency spacing, logarithmic by Abaqus default")
        );

        command.on_enter([&parser, frequency_scale](const fem::io::dsl::Keys& keys) {
            auto& state = parser.step_state();
            logging::error(state.step_active && !parser.active_loadcase(),
                "STEP must contain exactly one supported procedure card");
            logging::error(keys.has("DIRECT"),
                "Only STEADY STATE DYNAMICS, DIRECT is supported");
            logging::error(!state.nlgeom,
                "STEADY STATE DYNAMICS does not support NLGEOM in FEMaster");

            *frequency_scale = keys.raw("FREQUENCYSCALE");
            auto loadcase = std::make_unique<loadcase::LinearHarmonic>();

            parser.begin_loadcase(std::move(loadcase));
        });

        command.variant(fem::io::dsl::Variant::make()
            .segment(fem::io::dsl::Segment::make()
                .range(fem::io::dsl::LineRange{}.min(1))
                .pattern(fem::io::dsl::Pattern::make()
                    .fixed<Precision, 5>().name("DATA")
                        .desc("Lower frequency, upper frequency, point count, bias, scale factor")
                        .on_missing(std::numeric_limits<Precision>::quiet_NaN())
                        .on_empty  (std::numeric_limits<Precision>::quiet_NaN())
                )
                .bind([&parser, frequency_scale](const std::array<Precision, 5>& data) {
                    auto* active_loadcase = parser.active_loadcase();
                    auto* loadcase = active_loadcase != nullptr ? active_loadcase->as<loadcase::LinearHarmonic>() : nullptr;
                    logging::error(loadcase != nullptr && !std::isnan(data[0]) && data[0] >= Precision(0),
                        "STEADY STATE DYNAMICS requires a non-negative lower frequency");

                    const Precision bias = std::isnan(data[3]) ? Precision(1) : data[3];
                    logging::error(std::abs(bias - Precision(1)) <= Precision(1e-12),
                        "Biased steady-state frequency spacing is not supported");
                    logging::error(std::isnan(data[4])
                                || std::abs(data[4] - Precision(1)) <= Precision(1e-12),
                        "Steady-state frequency scale factors other than 1 are not supported");

                    const Precision lower = data[0];
                    const Precision upper = std::isnan(data[1]) ? Precision(0) : data[1];
                    if (upper == Precision(0)) {
                        loadcase->frequencies.push_back(lower);
                        return;
                    }

                    logging::error(upper >= lower,
                        "Steady-state frequency range requires upper >= lower");

                    Index count = 20;
                    if (!std::isnan(data[2])) {
                        const Index requested = static_cast<Index>(std::llround(data[2]));
                        logging::error(std::abs(data[2] - static_cast<Precision>(requested)) <= Precision(1e-12),
                            "Steady-state frequency point count must be an integer");
                        if (requested >= 2) {
                            count = requested;
                        }
                    }

                    logging::error(*frequency_scale != "LOGARITHMIC" || lower > Precision(0),
                        "Logarithmic steady-state frequency ranges require a positive lower frequency");

                    for (Index i = 0; i < count; ++i) {
                        const Precision xi = static_cast<Precision>(i) /
                                             static_cast<Precision>(count - 1);
                        if (*frequency_scale == "LINEAR") {
                            loadcase->frequencies.push_back(lower + xi * (upper - lower));
                        } else {
                            loadcase->frequencies.push_back(std::exp(
                                std::log(lower) + xi * (std::log(upper) - std::log(lower))
                            ));
                        }
                    }
                })
            )
        );
    });

    // ---------------------------------------------------------------------
    // Step terminator
    // ---------------------------------------------------------------------
    registry.command("ENDSTEP", [&](fem::io::dsl::Command& command) {
        command.allow_if(fem::io::dsl::Condition::parent_is({
            "STATIC", "FREQUENCY", "BUCKLE", "DYNAMIC", "STEADYSTATEDYNAMICS", "HEATTRANSFER"
        }));
        command.closes_parent();
        command.doc("Execute and finish the active Abaqus analysis step.");

        command.on_enter([&parser](const fem::io::dsl::Keys&) {
            auto& state = parser.step_state();
            logging::error(state.step_active && parser.active_loadcase() != nullptr,
                "END STEP requires one active supported procedure");

            // All preceding commands have already updated ModelData. Execute
            // against that current state without copying condition definitions.
            parser.end_loadcase();
            state.step_active = false;
        });

        command.variant(fem::io::dsl::Variant::make());
    });
}

} // namespace fem::io::reader::commands
