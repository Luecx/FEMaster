/**
 * @file test_coords.cpp
 * @brief Tests the rectangular and cylindrical coordinate systems and Euler rotations.
 *
 * The tests check point round trips, orthonormality and handedness of the
 * evaluated bases, rejection of degenerate definitions and rigid placement of
 * coordinate systems. The analytical vector gradient of the cylindrical basis
 * and the analytical derivatives of the composed Euler rotation are compared
 * against central differences.
 *
 * @see cos::RectangularSystem
 * @see cos::CylindricalSystem
 * @see math::euler
 */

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

    // Arbitrary evaluation point and fixed local vector components
    const Vec3 point_global = Vec3(0.3, -1.2, 2.5);
    const Vec3 components   = Vec3(1.0,  2.0, 3.0);

    // Constant basis at the evaluation point
    const Mat3 basis = sys.basis(point_global);

    // The x axis follows the supplied direction, points round-trip and the gradient vanishes
    check_basis(basis);
    EXPECT_NEAR((basis.col(0) - Vec3(1, 2, 3).normalized()).norm(), 0, tolerance);
    EXPECT_NEAR((sys.to_global(sys.to_local(point_global)) - point_global).norm(), 0, tolerance);
    EXPECT_NEAR(sys.vector_gradient(point_global, components).norm(), 0, tolerance);
}

TEST(Coords_Rectangular, Constructors) {
    // A single direction is completed to a proper orthonormal frame
    const cos::RectangularSystem single("R", Vec3(2, 3, 4));
    check_basis(single.basis(Vec3::Zero()));

    // A proper orthonormal basis is stored unchanged
    const Mat3 rotation = math::euler::rotation_matrix(0.2, -0.5, 0.9);
    const cos::RectangularSystem matrix("R", rotation);
    EXPECT_NEAR((matrix.basis(Vec3::Zero()) - rotation).norm(), 0, tolerance);

    // Degenerate directions and bases
    const Vec3 zero      = Vec3::Zero();
    const Vec3 invalid   = Vec3(std::numeric_limits<Precision>::quiet_NaN(), 1, 2);
    const Mat3 reflected = Vec3(1, 1, -1).asDiagonal();
    const Mat3 scaled    = 2 * Mat3::Identity();

    // Every degenerate definition is rejected
    EXPECT_ANY_THROW(cos::RectangularSystem("R", zero));
    EXPECT_ANY_THROW(cos::RectangularSystem("R", invalid));
    EXPECT_ANY_THROW(cos::RectangularSystem("R", Vec3(1, 0, 0), zero));
    EXPECT_ANY_THROW(cos::RectangularSystem("R", Vec3(1, 2, 3), Vec3(2, 4, 6)));
    EXPECT_ANY_THROW(cos::RectangularSystem("R", reflected));
    EXPECT_ANY_THROW(cos::RectangularSystem("R", scaled));
}

TEST(Coords_Rectangular, Transformed) {
    const cos::RectangularSystem sys("R", Vec3(1, 2, 3), Vec3(-2, 1, 4));

    // Rigid placement; the translation must not affect an orientation
    const Mat3 rotation    = math::euler::rotation_matrix(0.2, -0.5, 0.9);
    const Vec3 translation = Vec3(10, -5, 3);

    // Placed copy of the system
    const auto copy = sys.transformed(rotation, translation);

    // The copy keeps the name and carries the rotated basis
    EXPECT_EQ(copy->name, sys.name);
    EXPECT_NEAR((copy->basis(Vec3::Zero()) - rotation * sys.basis(Vec3::Zero())).norm(), 0, tolerance);
}

TEST(Coords_Cylindrical, RoundTripAndAxes) {
    const cos::CylindricalSystem cyl("C", Vec3(1, 2, 3), Vec3(2, 3, 3), Vec3(0, 3, 4));

    // Azimuths covering all quadrants
    const std::array<Precision, 5> angles{0, 0.7, -1.2, 2.7, -2.7};

    for (const Precision theta : angles) {
        // Evaluation point off the axis and its projection onto the axis
        const Vec3 point_local      = Vec3(2.5, theta, -0.3);
        const Vec3 axis_point_local = Vec3(0.0, theta, -0.3);

        // Corresponding global points and the basis at the evaluation point
        const Vec3 point_global      = cyl.to_global(point_local);
        const Vec3 axis_point_global = cyl.to_global(axis_point_local);
        const Mat3 basis             = cyl.basis(point_global);

        // Points round-trip and the radial direction points away from the axis
        EXPECT_NEAR((cyl.to_local(point_global) - point_local).norm(), 0, tolerance);
        EXPECT_NEAR((cyl.to_global(cyl.to_local(point_global)) - point_global).norm(), 0, tolerance);
        check_basis(basis);
        EXPECT_NEAR((basis.col(0) - (point_global - axis_point_global).normalized()).norm(), 0, tolerance);
    }

    // Point on the cylinder axis
    const Vec3 axis_point_local  = Vec3(0, 0, 2);
    const Vec3 axis_point_global = cyl.to_global(axis_point_local);
    const Vec3 components        = Vec3(1, 2, 3);

    // Point mappings remain valid on the axis, the basis and its gradient do not
    EXPECT_NEAR(cyl.to_local(axis_point_global).x(), 0, tolerance);
    EXPECT_NEAR((cyl.to_global(cyl.to_local(axis_point_global)) - axis_point_global).norm(), 0, tolerance);
    EXPECT_ANY_THROW(cyl.basis(axis_point_global));
    EXPECT_ANY_THROW(cyl.vector_gradient(axis_point_global, components));

    // Coincident and collinear defining points are rejected
    EXPECT_ANY_THROW(cos::CylindricalSystem("C", Vec3(0, 0, 0), Vec3(0, 0, 0), Vec3(0, 1, 0)));
    EXPECT_ANY_THROW(cos::CylindricalSystem("C", Vec3(0, 0, 0), Vec3(1, 0, 0), Vec3(2, 0, 0)));
}

TEST(Coords_Cylindrical, VectorGradient) {
    const cos::CylindricalSystem cyl("C", Vec3(1, 2, 3), Vec3(2, 3, 3), Vec3(0, 3, 4));

    // Fixed local vector components and evaluation point in cylindrical coordinates
    const Vec3 components  = Vec3(1.7, -0.4, 0.9);
    const Vec3 point_local = Vec3(2.5, -0.8, 1.2);

    // Evaluation point in global coordinates and central-difference step
    const Vec3      point_global = cyl.to_global(point_local);
    const Precision h            = std::cbrt(std::numeric_limits<Precision>::epsilon());

    // Numerical gradient, one global coordinate per column
    Mat3 numerical;
    for (int i = 0; i < 3; ++i) {
        Vec3 delta = Vec3::Zero();
        delta(i)   = h;

        const Mat3 basis_plus  = cyl.basis(point_global + delta);
        const Mat3 basis_minus = cyl.basis(point_global - delta);
        numerical.col(i) = (basis_plus - basis_minus) * components / (2 * h);
    }

    // The analytical gradient matches the central differences
    EXPECT_NEAR((cyl.vector_gradient(point_global, components) - numerical).norm(), 0, 50 * h * h);
}

TEST(Coords_Cylindrical, Transformed) {
    const cos::CylindricalSystem cyl("C", Vec3(1, 2, 3), Vec3(2, 3, 3), Vec3(0, 3, 4));

    // Rigid placement
    const Mat3 rotation    = math::euler::rotation_matrix(0.2, -0.5, 0.9);
    const Vec3 translation = Vec3(10, -5, 3);

    // Fixed local vector components and evaluation point in cylindrical coordinates
    const Vec3 components  = Vec3(1.7, -0.4, 0.9);
    const Vec3 point_local = Vec3(2.5, -0.8, 1.2);

    // Evaluation point before and after placement, and the placed copy
    const Vec3 point_global        = cyl.to_global(point_local);
    const Vec3 placed_point_global = rotation * point_global + translation;
    const auto copy                = cyl.transformed(rotation, translation);

    // The copy keeps the name, maps the same local point to the placed point and
    // leaves the source unchanged
    EXPECT_EQ(copy->name, cyl.name);
    EXPECT_NEAR((copy->to_global(point_local) - placed_point_global).norm(), 0, tolerance);
    EXPECT_NEAR((copy->to_local(placed_point_global) - point_local).norm(), 0, tolerance);
    EXPECT_NEAR((copy->basis(placed_point_global) - rotation * cyl.basis(point_global)).norm(), 0, tolerance);
    EXPECT_NEAR((cyl.to_global(point_local) - point_global).norm(), 0, tolerance);

    // Vector gradient of the source and the copy; it transforms as R * G * R^T
    const Mat3 gradient        = cyl.vector_gradient(point_global, components);
    const Mat3 placed_gradient = copy->vector_gradient(placed_point_global, components);
    EXPECT_NEAR((placed_gradient - rotation * gradient * rotation.transpose()).norm(), 0, tolerance);
}

TEST(Euler, RotationsAndDerivatives) {
    using namespace math::euler;

    // Angles of the composed rotation and central-difference step
    const Vec3      angles = Vec3(0.37, -1.10, 2.00);
    const Precision h      = std::cbrt(std::numeric_limits<Precision>::epsilon());

    // Single-axis and composed rotations are proper orthonormal
    check_basis(rotation_x(angles.x()));
    check_basis(rotation_y(angles.y()));
    check_basis(rotation_z(angles.z()));
    check_basis(rotation_matrix(angles.x(), angles.y(), angles.z()));

    // Analytical partial derivatives of the composed rotation
    const std::array<Mat3, 3> analytical{
        derivative_rot_x(angles.x(), angles.y(), angles.z()),
        derivative_rot_y(angles.x(), angles.y(), angles.z()),
        derivative_rot_z(angles.x(), angles.y(), angles.z())
    };

    // Compare against central differences in each angle
    for (int i = 0; i < 3; ++i) {
        Vec3 plus  = angles;
        Vec3 minus = angles;
        plus(i)  += h;
        minus(i) -= h;

        const Mat3 rotation_plus  = rotation_matrix(plus.x(),  plus.y(),  plus.z());
        const Mat3 rotation_minus = rotation_matrix(minus.x(), minus.y(), minus.z());
        const Mat3 numerical      = (rotation_plus - rotation_minus) / (2 * h);

        EXPECT_NEAR((analytical[i] - numerical).norm(), 0, 50 * h * h);
    }
}
