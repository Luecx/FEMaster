/**
 * @file test_radiation.cpp
 * @brief Tests Stefan-Boltzmann surface radiation and its consistent tangent.
 *
 * Covers the surface integration of the quartic law on all face types, the
 * parameter validation and an analytical conducting slab radiating against
 * an ambient environment with all constraint methods.
 *
 * @author Finn Eggers
 * @date 18.12.2026
 */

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

/**
 * @brief Checks the integrated heat flow and tangent on every surface type.
 *
 * Heat flow and tangent are integrated as local shape-vector and shape-matrix
 * fields, exactly as Radiation assembles them. A uniform temperature must reproduce area * q(T) in total and vanish at the
 * ambient temperature. For a nonuniform temperature the tangent must be
 * symmetric and match central finite differences of the heat flow.
 */
TEST(Radiation, UniformFluxAndConsistentTangent) {
    // Tolerances for the integrals and the finite-difference tangent
    constexpr bool      is_double = sizeof(Precision) == 8;
    constexpr Precision step      = is_double ? Precision(1e-3) : Precision(1e-1);
    constexpr Precision fd_tol    = is_double ? Precision(1e-7) : Precision(1e-2);
    const Precision     tol       = std::max(Precision(1e-8), Precision(100) * std::numeric_limits<Precision>::epsilon());

    // Stefan-Boltzmann law with emissivity 0.8 against 300 K
    const Precision ambient = Precision(300);
    const Precision c       = Precision(0.8) * bc::Radiation::sigma_si;
    const auto      law     = [=](Precision t) -> std::pair<Precision, Precision> {
        return {
            c * (t - ambient) * (t + ambient) * (t * t + ambient * ambient),
            4 * c * t * t * t
        };
    };

    auto check = [&](const model::SurfaceInterface& surface) {
        // Flat surface in the x-y plane at its natural coordinates
        const Index n       = surface.n_nodes;
        const auto  natural = surface.node_coords_natural();

        model::Field positions("POSITION", model::FieldDomain::NODE, n, 3);
        positions.set_zero();
        for (Index i = 0; i < n; ++i) {
            positions(i, 0) = natural(i, 0);
            positions(i, 1) = natural(i, 1);
        }

        const Precision area      = surface.area(positions);
        const Precision reference = area * law(Precision(400)).first;

        // Heat flow and tangent with T = N^T T_e interpolated at every quadrature point
        const Index p         = surface.interpolation_order();
        const auto  integrate = [&](const DynamicVector& nodal, DynamicVector& heat, DynamicMatrix& jacobian) {
            const auto at = [&](const Vec2& local) { return surface.shape_function(local).dot(nodal); };
            heat     = surface.integrate_scalar_shape_vector(positions,
                [&](const Vec2& local, const Vec3&) { return law(at(local)).first; },
                bc::Radiation::law_degree * p);
            jacobian = surface.integrate_scalar_shape_matrix(positions,
                [&](const Vec2& local, const Vec3&) { return law(at(local)).second; },
                (bc::Radiation::law_degree - 1) * p);
        };

        DynamicVector temperatures = DynamicVector::Constant(n, Precision(400));
        DynamicVector g;
        DynamicMatrix J;

        // Uniform temperature reproduces area * q(T) and area * q'(T)
        integrate(temperatures, g, J);
        EXPECT_NEAR(g.sum(), reference, tol * reference);
        EXPECT_NEAR(J.sum(), area * law(Precision(400)).second, tol * area * law(Precision(400)).second);

        // No exchange at the ambient temperature
        temperatures.setConstant(ambient);
        integrate(temperatures, g, J);
        EXPECT_NEAR(g.norm(), 0, tol * reference);

        // Heat flows into a surface colder than the environment
        temperatures.setConstant(Precision(250));
        integrate(temperatures, g, J);
        EXPECT_LT(g.sum(), 0);

        // Nonuniform temperature with a symmetric tangent
        for (Index i = 0; i < n; ++i) {
            temperatures(i) = Precision(320 + 11 * i);
        }
        integrate(temperatures, g, J);
        EXPECT_TRUE(J.isApprox(J.transpose(), tol));

        // Each tangent column matches central differences of the heat flow
        for (Index i = 0; i < n; ++i) {
            DynamicVector plus;
            DynamicVector minus;
            DynamicMatrix unused;

            temperatures(i) += step;
            integrate(temperatures, plus, unused);
            temperatures(i) -= 2 * step;
            integrate(temperatures, minus, unused);
            temperatures(i) += step;

            EXPECT_TRUE(J.col(i).isApprox((plus - minus) / (2 * step), fd_tol));
        }
    };

    check(model::Surface3({0, 1, 2}));
    check(model::Surface4({0, 1, 2, 3}));
    check(model::Surface6({0, 1, 2, 3, 4, 5}));
    check(model::Surface8({0, 1, 2, 3, 4, 5, 6, 7}));
}

/**
 * @brief Checks the effective coefficient and the rejection of invalid parameters.
 */
TEST(Radiation, CoefficientValidation) {
    // Valid parameters scale epsilon * sigma
    bc::Radiation radiation;
    radiation.ambient_temperature_ = Precision(300);
    radiation.emissivity_          = Precision(0.8);
    EXPECT_DOUBLE_EQ(radiation.coefficient(2), 2 * radiation.emissivity_ * radiation.stefan_boltzmann_);

    // Negative amplitude
    EXPECT_THROW(radiation.coefficient(-1), std::exception);

    // Emissivity above one
    radiation.emissivity_ = Precision(1.1);
    EXPECT_THROW(radiation.coefficient(1), std::exception);

    // Negative absolute ambient temperature
    radiation.emissivity_          = Precision(1);
    radiation.ambient_temperature_ = Precision(-1);
    EXPECT_THROW(radiation.coefficient(1), std::exception);
}

/**
 * @brief Solves a unit cube conducting from a hot face to a radiating face.
 *
 * The one-dimensional balance k / L (500 - T) = epsilon sigma (T^4 - 300^4)
 * is solved by bisection and compared with the radiating face temperature for
 * elimination, null-space and Lagrange constraints.
 */
TEST(Radiation, ConductingSlabAgainstAmbient) {
    // Tolerances on the prescribed and the radiating face
    constexpr bool      is_double = sizeof(Precision) == 8;
    constexpr Precision hot_tol   = is_double ? Precision(1e-6) : Precision(1e-2);
    constexpr Precision top_tol   = is_double ? Precision(1e-5) : Precision(1e-2);

    // Exact 1D balance k / L (500 - T) = epsilon sigma (T^4 - 300^4)
    const Precision c     = Precision(0.8) * bc::Radiation::sigma_si;
    Precision       lower = Precision(300);
    Precision       upper = Precision(500);
    for (int i = 0; i < 50; ++i) {
        const Precision t = (lower + upper) / 2;
        if (10 * (500 - t) > c * (t * t * t * t - Precision(300) * 300 * 300 * 300)) lower = t;
        else                                                                          upper = t;
    }
    const Precision expected = (lower + upper) / 2;

    for (const std::string method : {"ELIMINATION", "NULLSPACE", "LAGRANGE"}) {
        SCOPED_TRACE(method);

        // Temporary input and result files of this constraint method
        const std::string input  = "tests/TMP_RADIATION_" + method + ".inp";
        const std::string output = "tests/TMP_RADIATION_" + method + ".res";

        // Write the deck; OP=MOD inside the step replaces the emissivity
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

        // Run the analysis
        io::reader::Parser parser;
        ASSERT_NO_THROW(parser.run(input, output));

        const auto& model = parser.model();
        ASSERT_NE(model._data->state.temperature, nullptr);
        const auto& temperature = *model._data->state.temperature;

        // Prescribed face keeps 500 K, radiating face matches the 1D balance
        for (const auto node : model.resolve_node_region("HOT")->data()) {
            EXPECT_NEAR(temperature(node, 0), 500, hot_tol);
        }
        for (const auto node : model.resolve_node_region("TOP")->data()) {
            EXPECT_NEAR(temperature(node, 0), expected, top_tol);
        }

        std::filesystem::remove(input);
        std::filesystem::remove(output);
    }
}
