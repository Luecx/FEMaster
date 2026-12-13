/**
 * @file rectangular_system.cpp
 * @brief Construction and evaluation of Cartesian orientations.
 * @author Finn Eggers
 * @date 06.03.2025
 */
#include "rectangular_system.h"

#include "../core/logging.h"

#include <Eigen/Geometry>
#include <Eigen/LU>
#include <cmath>
#include <limits>

namespace fem::cos {

/** @brief Completes the transverse directions of a frame from its x direction. */
RectangularSystem::RectangularSystem(const std::string& name, const Vec3& x)
    : CoordinateSystem(name) {
    const Precision length = x.stableNorm();
    logging::error(x.allFinite() && std::isfinite(length) && length > 0,
        "RECTANGULAR: invalid x direction in system ", name);

    basis_.col(0) = x / length;
    basis_.col(1) = basis_.col(0).unitOrthogonal();
    basis_.col(2) = basis_.col(0).cross(basis_.col(1));
}

/** @brief Constructs a right-handed frame anchored by x and the x-y plane. */
RectangularSystem::RectangularSystem(const std::string& name, const Vec3& x, const Vec3& y)
    : CoordinateSystem(name) {
    const Precision x_length = x.stableNorm();
    const Precision y_length = y.stableNorm();
    logging::error(x.allFinite() && y.allFinite()
        && std::isfinite(x_length) && std::isfinite(y_length) && x_length > 0 && y_length > 0,
        "RECTANGULAR: invalid direction in system ", name);

    const Vec3 e_x = x / x_length;
    const Vec3 normal = e_x.cross(y / y_length);
    const Precision length = normal.norm();
    logging::error(length > 64 * std::numeric_limits<Precision>::epsilon(),
        "RECTANGULAR: collinear directions in system ", name);

    const Vec3 e_z = normal / length;
    basis_.col(0) = e_x;
    basis_.col(1) = e_z.cross(e_x);
    basis_.col(2) = e_z;
}

/** @brief Stores a supplied proper orthonormal basis. */
RectangularSystem::RectangularSystem(const std::string& name, const Basis& basis)
    : CoordinateSystem(name), basis_(basis) {
    const Precision tolerance = 64 * std::numeric_limits<Precision>::epsilon();
    logging::error(basis_.allFinite()
        && (basis_.transpose() * basis_ - Mat3::Identity()).norm() <= tolerance
        && std::abs(basis_.determinant() - Precision(1)) <= tolerance,
        "RECTANGULAR: expected a proper orthonormal basis in system ", name);
}

/** @brief Maps a global Cartesian point to local coordinates. */
Vec3 RectangularSystem::to_local(const Vec3& point) const {
    return basis_.transpose() * point;
}

/** @brief Maps a local Cartesian point to global coordinates. */
Vec3 RectangularSystem::to_global(const Vec3& point) const {
    return basis_ * point;
}

/** @brief Returns the constant local basis. */
Basis RectangularSystem::basis(const Vec3&) const {
    return basis_;
}

/** @brief Returns zero because the basis is independent of position. */
Mat3 RectangularSystem::vector_gradient(const Vec3&, const Vec3&) const {
    return Mat3::Zero();
}

/** @brief Creates a rotated copy of the orientation. */
CoordinateSystem::Ptr RectangularSystem::transformed(const Mat3& rotation, const Vec3&) const {
    return std::make_shared<RectangularSystem>(name, Basis(rotation * basis_));
}

} // namespace fem::cos
