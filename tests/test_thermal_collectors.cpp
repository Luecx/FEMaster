/**
 * @file test_thermal_collectors.cpp
 * @brief Regression tests for mixed, analysis-local named thermal collectors.
 */

#include "../src/bc/thermal/radiation.h"
#include "../src/io/reader/parser.h"
#include "../src/model/model.h"

#include <gtest/gtest.h>

#include <filesystem>
#include <fstream>
#include <string>

using namespace fem;

namespace {

// Unit-area, unit-length conducting slab. All applied surface conditions
// are uniform, so each temperature plane has a single analytical value.
const char* slab = R"(*NODE
1,0,0,0
2,1,0,0
3,1,1,0
4,0,1,0
5,0,0,1
6,1,0,1
7,1,1,1
8,0,1,1
*ELEMENT,TYPE=C3D8,ELSET=SOLID
1,1,2,3,4,5,6,7,8
*NSET,NAME=BOTTOM
1,2,3,4
*NSET,NAME=TOP
5,6,7,8
*SURFACE,NAME=SKIN
1,S2
*MATERIAL,NAME=MAT
*ELASTIC,TYPE=ISO
1000,0.3
*CONDUCTIVITY
10
*SOLIDSECTION,ELSET=SOLID,MATERIAL=MAT
)";

struct Deck {
    std::string input;
    std::string output;

    explicit Deck(const std::string& tag)
        : input("tests/TMP_THERMAL_COLLECTOR_" + tag + ".inp"),
          output("tests/TMP_THERMAL_COLLECTOR_" + tag + ".res") {}

    ~Deck() {
        std::filesystem::remove(input);
        std::filesystem::remove(output);
    }
};

} // namespace

TEST(ThermalCollectors, MixedFamiliesAndAnalysisLocalSelection) {
    const std::string definitions = R"(*BOUNDARY,THERMAL_COLLECTOR=BC
BOTTOM,11,11,300
*CFLUX,THERMAL_COLLECTOR=MIXED
TOP,11,25
*HEATFLUX,THERMAL_COLLECTOR=MIXED
SKIN,20
*DSFLUX,NAME=MIXED
SKIN,S,10
*CONVECTION,THERMAL_COLLECTOR=MIXED
SKIN,5,293.15
*SFILM,THERMAL_COLLECTOR=MIXED
SKIN,F,293.15,3
*RADIATION,THERMAL_COLLECTOR=MIXED
SKIN,0.8,293.15
*CFLUX
TOP,11,1
)";

    // Deliberately select MIXED twice. It contains multiple families and
    // overlapping surface contributions, but each definition counts only once.
    const std::string first = R"(*LOADCASE,TYPE=STEADYHEATTRANSFER
*THERMALS
BC,MIXED,MIXED
*END
)";
    const std::string second = R"(*STEP
*HEAT TRANSFER, STEADY STATE
*THERMALS
BC
*END STEP
)";
    const std::string third = R"(*LOADCASE,TYPE=STEADYHEATTRANSFER
*THERMALS
BC,MIXED
*END
)";

    // With MIXED: 134 W enters at the top, balanced by conduction,
    // convection (h=8) and radiation. Without MIXED only the direct 4 W
    // remains; the bottom collector is explicitly reselected.
    constexpr double ambient = 293.15;
    auto residual = [=](double t) {
        const double radiation = 0.8 * bc::Radiation::sigma_si *
            (t*t*t*t - ambient*ambient*ambient*ambient);
        return 10 * (t - 300) + 8 * (t - ambient) + radiation - 134;
    };
    double lower = 300, upper = 400;
    for (int i = 0; i < 50; ++i) {
        const double mid = (lower + upper) / 2;
        if (residual(mid) < 0) lower = mid;
        else upper = mid;
    }
    const double mixed_temperature = (lower + upper) / 2;
    constexpr double tol = sizeof(Precision) == 8 ? 1e-5 : 1e-2;

    std::string steps;
    for (const auto& step : {first, second, third}) {
        steps += step;
        const bool mixed = step != second;
        Deck deck(mixed ? (step == first ? "FIRST" : "THIRD") : "SECOND");
        {
            std::ofstream out(deck.input);
            ASSERT_TRUE(out.is_open());
            out << slab << definitions << steps;
        }

        io::reader::Parser parser;
        ASSERT_NO_THROW(parser.run(deck.input, deck.output));
        const auto& model = parser.model();
        ASSERT_NE(model._data->state.temperature, nullptr);
        const auto& temperature = *model._data->state.temperature;
        for (const auto node : *model.resolve_node_region("BOTTOM")) {
            EXPECT_NEAR(temperature(node, 0), 300, tol);
        }
        for (const auto node : *model.resolve_node_region("TOP")) {
            EXPECT_NEAR(temperature(node, 0), mixed ? mixed_temperature : 300.4, tol);
        }
        ASSERT_TRUE(model._data->thermal_cols.has("MIXED"));
        EXPECT_EQ(model._data->thermal_cols.get("MIXED")->size(), 6);

        // Collector selection must not persist to an unselected analysis or
        // change direct input history. Family membership is independently kept.
        const auto& conditions = parser.conditions().target();
        EXPECT_EQ(conditions.get(bc::TEMPERATURE).size(), 1u);
        EXPECT_EQ(conditions.get(bc::CFLUX).size(), mixed ? 2u : 1u);
        EXPECT_EQ(conditions.get(bc::HEAT_FLUX).size(), mixed ? 2u : 0u);
        EXPECT_EQ(conditions.get(bc::CONVECTION).size(), mixed ? 2u : 0u);
        EXPECT_EQ(conditions.get(bc::RADIATION).size(), mixed ? 1u : 0u);
    }
}

TEST(ThermalCollectors, RejectsInvalidSelectionAndMechanicalBoundary) {
    const std::string invalid[] = {
        "*LOADCASE,TYPE=STEADYHEATTRANSFER\n*THERMALS\nMISSING\n*END\n",
        "*BOUNDARY,THERMAL_COLLECTOR=BC\nBOTTOM,1,1,0\n",
        "*BOUNDARY,THERMAL_COLLECTOR=BC\nBOTTOM,11,11,300\n"
        "*LOADCASE,TYPE=LINEARSTATIC\n*THERMALS\nBC\n*END\n"
    };

    for (int i = 0; i < 3; ++i) {
        Deck deck("INVALID_" + std::to_string(i));
        {
            std::ofstream out(deck.input);
            ASSERT_TRUE(out.is_open());
            out << slab << invalid[i];
        }
        io::reader::Parser parser;
        EXPECT_THROW(parser.run(deck.input, deck.output), std::exception);
    }
}
