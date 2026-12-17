#include "../src/bc/thermal/radiation.h"
#include "../src/io/reader/parser.h"
#include "../src/model/model.h"
#include "../src/model/geometry/surface/surface3.h"
#include "../src/model/geometry/surface/surface4.h"
#include "../src/model/geometry/surface/surface6.h"
#include "../src/model/geometry/surface/surface8.h"

#include <gtest/gtest.h>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>

using namespace fem;

TEST(Radiation, UniformFluxAndConsistentTangent) {
    auto check = [](const model::SurfaceInterface& surface) {
        const Index n = surface.n_nodes;
        const auto natural = surface.node_coords_natural();
        model::Field positions("POSITION", model::FieldDomain::NODE, n, 3);
        positions.set_zero();
        for (Index i = 0; i < n; ++i) {
            positions(i, 0) = natural(i, 0);
            positions(i, 1) = natural(i, 1);
        }
        const Precision tol = std::max(Precision(1e-8), Precision(100)*std::numeric_limits<Precision>::epsilon());
        const Precision ambient = 300, c = Precision(0.8) * bc::Radiation::sigma_si;
        const auto law = [=](Precision t) -> std::pair<Precision, Precision> {
            return {c * (t - ambient) * (t + ambient) * (t*t + ambient*ambient), 4*c*t*t*t};
        };
        DynamicVector temperatures = DynamicVector::Constant(n, 400);
        DynamicVector g;
        DynamicMatrix J;
        surface.integrate_scalar_nonlinear(positions, temperatures, law, g, J);
        const Precision area = surface.area(positions);
        EXPECT_NEAR(g.sum(), area * law(400).first, tol * area * law(400).first);
        EXPECT_NEAR(J.sum(), area * law(400).second, tol * area * law(400).second);
        temperatures.setConstant(ambient);
        surface.integrate_scalar_nonlinear(positions, temperatures, law, g, J);
        EXPECT_NEAR(g.norm(), 0, tol * area * law(400).first);
        temperatures.setConstant(250);
        surface.integrate_scalar_nonlinear(positions, temperatures, law, g, J);
        EXPECT_LT(g.sum(), 0);

        for (Index i = 0; i < n; ++i) temperatures(i) = 320 + 11*i;
        surface.integrate_scalar_nonlinear(positions, temperatures, law, g, J);
        EXPECT_TRUE(J.isApprox(J.transpose(), tol));
        for (Index i = 0; i < n; ++i) {
            constexpr Precision h = sizeof(Precision) == 8 ? Precision(0.001) : Precision(0.1);
            DynamicVector plus, minus;
            DynamicMatrix unused;
            temperatures(i) += h;
            surface.integrate_scalar_nonlinear(positions, temperatures, law, plus, unused);
            temperatures(i) -= 2*h;
            surface.integrate_scalar_nonlinear(positions, temperatures, law, minus, unused);
            temperatures(i) += h;
            EXPECT_TRUE(J.col(i).isApprox((plus-minus)/(2*h), sizeof(Precision) == 8 ? 1e-7 : 1e-2));
        }
    };
    check(model::Surface3({0, 1, 2}));
    check(model::Surface4({0, 1, 2, 3}));
    check(model::Surface6({0, 1, 2, 3, 4, 5}));
    check(model::Surface8({0, 1, 2, 3, 4, 5, 6, 7}));
}

TEST(Radiation, CoefficientValidation) {
    bc::Radiation radiation;
    radiation.ambient_temperature_ = 300;
    radiation.emissivity_ = 0.8;
    EXPECT_DOUBLE_EQ(radiation.coefficient(2), 2 * radiation.emissivity_ * radiation.stefan_boltzmann_);
    EXPECT_THROW(radiation.coefficient(-1), std::exception);
    radiation.emissivity_ = 1.1;
    EXPECT_THROW(radiation.coefficient(1), std::exception);
    radiation.emissivity_ = 1;
    radiation.ambient_temperature_ = -1;
    EXPECT_THROW(radiation.coefficient(1), std::exception);
}

TEST(Radiation, ConductingSlabAgainstAmbient) {
    for (const std::string method : {"ELIMINATION", "NULLSPACE", "LAGRANGE"}) {
        SCOPED_TRACE(method);
        const std::string input = "tests/TMP_RADIATION_" + method + ".inp";
        const std::string output = "tests/TMP_RADIATION_" + method + ".res";
        {
            std::ofstream out(input);
            ASSERT_TRUE(out.is_open());
            out << R"(*NODE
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
*NSET,NAME=HOT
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
*RADIATION
SKIN,0.2,300
*LOADCASE,TYPE=STEADYHEATTRANSFER
*BOUNDARY
HOT,11,11,500
*RADIATION,OP=MOD
SKIN,0.8,300
*CONSTRAINTMETHOD,TYPE=)" << method << "\n*END\n";
        }
        io::reader::Parser parser;
        ASSERT_NO_THROW(parser.run(input, output));
        const auto& model = parser.model();
        ASSERT_NE(model._data->temperature, nullptr);
        const auto& temperature = *model._data->temperature;
        // Exact 1D balance: k/L*(500-T) = emissivity*sigma*(T^4-300^4).
        const Precision c = Precision(0.8) * bc::Radiation::sigma_si;
        Precision lower = 300, upper = 500;
        for (int i = 0; i < 50; ++i) {
            const Precision t = (lower + upper) / 2;
            if (10*(500-t) > c*(t*t*t*t - Precision(300)*300*300*300)) lower = t;
            else upper = t;
        }
        for (const auto node : model.resolve_node_region("HOT")->data())
            EXPECT_NEAR(temperature(node, 0), 500, sizeof(Precision) == 8 ? 1e-6 : 1e-2);
        for (const auto node : model.resolve_node_region("TOP")->data())
            EXPECT_NEAR(temperature(node, 0), (lower+upper)/2, sizeof(Precision) == 8 ? 1e-5 : 1e-2);
        std::filesystem::remove(input);
        std::filesystem::remove(output);
    }
}
