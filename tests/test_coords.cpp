#include "../src/cos/rectangular_system.h"
#include "../src/cos/cylindrical_system.h"
#include "../src/math/euler.h"

#include <gtest/gtest.h>
#include <Eigen/LU>

#include <array>
#include <cmath>
#include <limits>

using namespace fem;

namespace {

constexpr Precision tolerance = 128 * std::numeric_limits<Precision>::epsilon();

void check_basis(const Mat3& basis) {
    EXPECT_NEAR((basis.transpose() * basis - Mat3::Identity()).norm(), 0, tolerance);
    EXPECT_NEAR(basis.determinant(), 1, tolerance);
}

} // namespace

TEST(Coords_Rectangular, RoundTrip) {
    const cos::RectangularSystem sys("R", Vec3(1, 2, 3), Vec3(-2, 1, 4));

    // Evaluate the basis at an arbitrary point
    const Vec3 point(0.3, -1.2, 2.5);
    const Mat3 basis = sys.basis(point);

    check_basis(basis);
    EXPECT_NEAR((basis.col(0) - Vec3(1, 2, 3).normalized()).norm(), 0, tolerance);
    EXPECT_NEAR((sys.to_global(sys.to_local(point)) - point).norm(), 0, tolerance);
    EXPECT_NEAR(sys.vector_gradient(point, Vec3(1, 2, 3)).norm(), 0, tolerance);
}

TEST(Coords_Rectangular, Constructors) {
    const cos::RectangularSystem single("R", Vec3(2, 3, 4));
    check_basis(single.basis(Vec3::Zero()));

    // A proper orthonormal basis is stored unchanged
    const Mat3 rotation = math::euler::rotation_matrix(0.2, -0.5, 0.9);
    const cos::RectangularSystem matrix("R", rotation);
    EXPECT_NEAR((matrix.basis(Vec3::Zero()) - rotation).norm(), 0, tolerance);

    // Degenerate directions and invalid bases are rejected
    const Vec3 zero      = Vec3::Zero();
    const Vec3 invalid(std::numeric_limits<Precision>::quiet_NaN(), 1, 2);
    const Mat3 reflected = Vec3(1, 1, -1).asDiagonal();
    const Mat3 scaled    = 2 * Mat3::Identity();
    EXPECT_ANY_THROW(cos::RectangularSystem("R", zero));
    EXPECT_ANY_THROW(cos::RectangularSystem("R", invalid));
    EXPECT_ANY_THROW(cos::RectangularSystem("R", Vec3(1, 0, 0), zero));
    EXPECT_ANY_THROW(cos::RectangularSystem("R", Vec3(1, 2, 3), Vec3(2, 4, 6)));
    EXPECT_ANY_THROW(cos::RectangularSystem("R", reflected));
    EXPECT_ANY_THROW(cos::RectangularSystem("R", scaled));
}

TEST(Coords_Rectangular, Transformed) {
    const cos::RectangularSystem sys("R", Vec3(1, 2, 3), Vec3(-2, 1, 4));

    // Rotate the system; the translation must be ignored
    const Mat3 rotation = math::euler::rotation_matrix(0.2, -0.5, 0.9);
    const auto copy     = sys.transformed(rotation, Vec3(10, -5, 3));

    EXPECT_EQ(copy->name, sys.name);
    EXPECT_NEAR((copy->basis(Vec3::Zero()) - rotation * sys.basis(Vec3::Zero())).norm(), 0, tolerance);
}

TEST(Coords_Cylindrical, RoundTripAndAxes) {
    const cos::CylindricalSystem cyl("C", Vec3(1, 2, 3), Vec3(2, 3, 3), Vec3(0, 3, 4));

    // Azimuths covering all quadrants
    const std::array<Precision, 5> angles{0, 0.7, -1.2, 2.7, -2.7};

    for (const Precision theta : angles) {
        const Vec3 local(2.5, theta, -0.3);
        const Vec3 point = cyl.to_global(local);
        EXPECT_NEAR((cyl.to_local(point) - local).norm(), 0, tolerance);
        EXPECT_NEAR((cyl.to_global(cyl.to_local(point)) - point).norm(), 0, tolerance);
        const Mat3 basis = cyl.basis(point);
        check_basis(basis);
        const Vec3 axis_point = cyl.to_global(Vec3(0, theta, local.z()));
        EXPECT_NEAR((basis.col(0) - (point - axis_point).normalized()).norm(), 0, tolerance);
    }

    const Vec3 axis_point = cyl.to_global(Vec3(0, 0, 2));
    EXPECT_NEAR(cyl.to_local(axis_point).x(), 0, tolerance);
    EXPECT_NEAR((cyl.to_global(cyl.to_local(axis_point)) - axis_point).norm(), 0, tolerance);
    EXPECT_ANY_THROW(cyl.basis(axis_point));
    EXPECT_ANY_THROW(cyl.vector_gradient(axis_point, Vec3(1, 2, 3)));

    EXPECT_ANY_THROW(cos::CylindricalSystem("C", Vec3(0, 0, 0), Vec3(0, 0, 0), Vec3(0, 1, 0)));
    EXPECT_ANY_THROW(cos::CylindricalSystem("C", Vec3(0, 0, 0), Vec3(1, 0, 0), Vec3(2, 0, 0)));
}

TEST(Coords_Cylindrical, VectorGradient) {
    const cos::CylindricalSystem cyl("C", Vec3(1, 2, 3), Vec3(2, 3, 3), Vec3(0, 3, 4));

    // Evaluation point, fixed local components and central-difference step
    const Vec3      point = cyl.to_global(Vec3(2.5, -0.8, 1.2));
    const Vec3      components(1.7, -0.4, 0.9);
    const Precision h     = std::cbrt(std::numeric_limits<Precision>::epsilon());

    // Numerical gradient, one global coordinate per column
    Mat3 numerical;
    for (int i = 0; i < 3; ++i) {
        Vec3 delta = Vec3::Zero();
        delta(i)   = h;
        numerical.col(i) = ((cyl.basis(point + delta) - cyl.basis(point - delta)) * components) / (2 * h);
    }

    EXPECT_NEAR((cyl.vector_gradient(point, components) - numerical).norm(), 0, 50 * h * h);
}

TEST(Coords_Cylindrical, Transformed) {
    const cos::CylindricalSystem cyl("C", Vec3(1, 2, 3), Vec3(2, 3, 3), Vec3(0, 3, 4));

    // Rigid placement
    const Mat3 rotation = math::euler::rotation_matrix(0.2, -0.5, 0.9);
    const Vec3 translation(10, -5, 3);

    // Reference point before and after placement
    const Vec3 local(2.5, -0.8, 1.2);
    const Vec3 point        = cyl.to_global(local);
    const Vec3 placed_point = rotation * point + translation;
    const auto copy         = cyl.transformed(rotation, translation);

    EXPECT_EQ(copy->name, cyl.name);
    EXPECT_NEAR((copy->to_global(local) - placed_point).norm(), 0, tolerance);
    EXPECT_NEAR((copy->to_local(placed_point) - local).norm(), 0, tolerance);
    EXPECT_NEAR((copy->basis(placed_point) - rotation * cyl.basis(point)).norm(), 0, tolerance);
    EXPECT_NEAR((cyl.to_global(local) - point).norm(), 0, tolerance);

    // The vector gradient transforms as R * G * R^T
    const Vec3 components(1.7, -0.4, 0.9);
    EXPECT_NEAR((copy->vector_gradient(placed_point, components)
                 - rotation * cyl.vector_gradient(point, components) * rotation.transpose()).norm(), 0, tolerance);
}

TEST(Euler, RotationsAndDerivatives) {
    using namespace math::euler;
    check_basis(rotation_x(0.37));
    check_basis(rotation_y(-1.1));
    check_basis(rotation_z(2.0));
    const Vec3 angles(0.37, -1.1, 2.0);
    check_basis(rotation_matrix(angles.x(), angles.y(), angles.z()));

    // Analytical partial derivatives of the composed rotation
    const std::array<Mat3, 3> analytical{
        derivative_rot_x(angles.x(), angles.y(), angles.z()),
        derivative_rot_y(angles.x(), angles.y(), angles.z()),
        derivative_rot_z(angles.x(), angles.y(), angles.z())
    };

    // Compare against central differences in each angle
    const Precision h = std::cbrt(std::numeric_limits<Precision>::epsilon());
    for (int i = 0; i < 3; ++i) {
        Vec3 plus  = angles;
        Vec3 minus = angles;
        plus(i)  += h;
        minus(i) -= h;
        const Mat3 numerical = (rotation_matrix(plus.x(), plus.y(), plus.z())
                              - rotation_matrix(minus.x(), minus.y(), minus.z())) / (2 * h);
        EXPECT_NEAR((analytical[i] - numerical).norm(), 0, 50 * h * h);
    }
}
