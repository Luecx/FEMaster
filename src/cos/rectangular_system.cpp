/**
 * @file rectangular_system.cpp
 * @brief Implements Cartesian basis construction, point mappings and placement.
 *
 * The coordinate-system implementation constructs right-handed orthonormal axes
 * from normalized directions and cross products, or validates a supplied basis
 * matrix. With one prescribed axis the transverse directions are completed
 * arbitrarily; with two prescribed axes their plane determines the orientation.
 * Degenerate directions are rejected rather than silently replaced.
 *
 * The definition stores one basis matrix B. Local-to-global mappings use B and
 * global-to-local mappings use B.transpose(), without a spatial offset. The
 * basis is constant, so the spatial derivative of B times any fixed local vector
 * vanishes. Rigid placement creates a rotated independent definition.
 *
 * Constitutive transformations and orientation sensitivities remain the
 * responsibility of sections and elements. General Euler rotation matrices and
 * their analytical derivatives reside in math/euler.cpp; this implementation
 * changes no solver state.
 *
 * @see RectangularSystem
 * @see CoordinateSystem
 * @see math::euler
 *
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

/**
 * @brief Completes the transverse directions of a frame from its x direction.
 *
 * Normalize the supplied direction and select an arbitrary orthogonal unit
 * direction for y. Their cross product fixes z and the right-handed orientation.
 *
 * @param name Immutable definition identifier.
 * @param x    Finite nonzero global direction of the local x axis.
 */
RectangularSystem::RectangularSystem(const std::string& name, const Vec3& x)
    : CoordinateSystem(name) {
    // Length of the supplied direction
    const Precision length = x.stableNorm();

    // Validate the supplied direction
    logging::error(x.allFinite(),
        "RECTANGULAR: x direction is not finite in system ", name);
    logging::error(std::isfinite(length) && length > 0,
        "RECTANGULAR: x direction has invalid length in system ", name);

    // Normalize x and complete an arbitrary right-handed transverse pair
    basis_.col(0) = x / length;
    basis_.col(1) = basis_.col(0).unitOrthogonal();
    basis_.col(2) = basis_.col(0).cross(basis_.col(1));
}

/**
 * @brief Constructs a right-handed frame anchored by x and the x-y plane.
 *
 * Normalize both input directions before computing their cross product so the
 * collinearity check depends on the angle between them, not on their lengths.
 * The normalized cross product defines z; z cross x defines the transverse
 * component of y and completes the orthonormal triad.
 *
 * @param name Immutable definition identifier.
 * @param x    Global direction anchoring the local x axis.
 * @param y    Global direction defining the desired x-y plane.
 */
RectangularSystem::RectangularSystem(const std::string& name, const Vec3& x, const Vec3& y)
    : CoordinateSystem(name) {
    // Lengths of the supplied directions
    const Precision x_length = x.stableNorm();
    const Precision y_length = y.stableNorm();

    // Unit x direction and normal of the x-y plane. Both inputs are normalized
    // first, so the collinearity check depends only on the enclosed angle.
    const Vec3      e_x    = x / x_length;
    const Vec3      normal = e_x.cross(y / y_length);
    const Precision length = normal.norm();

    // Validate the supplied directions and their plane
    logging::error(x.allFinite(),
        "RECTANGULAR: x direction is not finite in system ", name);
    logging::error(y.allFinite(),
        "RECTANGULAR: y direction is not finite in system ", name);
    logging::error(std::isfinite(x_length) && x_length > 0,
        "RECTANGULAR: x direction has invalid length in system ", name);
    logging::error(std::isfinite(y_length) && y_length > 0,
        "RECTANGULAR: y direction has invalid length in system ", name);
    logging::error(length > 64 * std::numeric_limits<Precision>::epsilon(),
        "RECTANGULAR: collinear directions in system ", name);

    // Complete the right-handed triad: z is the unit normal and y = z cross x
    const Vec3 e_z = normal / length;
    basis_.col(0) = e_x;
    basis_.col(1) = e_z.cross(e_x);
    basis_.col(2) = e_z;
}

/**
 * @brief Stores a supplied proper orthonormal basis.
 *
 * Validate both orthonormality and positive handedness. The input is retained
 * without modification when valid; reflections and nonorthogonal matrices
 * are rejected instead of silently constructing a different orientation.
 *
 * @param name  Immutable definition identifier.
 * @param basis Local unit directions expressed as global Cartesian columns.
 */
RectangularSystem::RectangularSystem(const std::string& name, const Basis& basis)
    : CoordinateSystem(name),
      basis_          (basis) {
    // Deviation from B^T B = I and det(B) = +1, compared at working precision
    const Precision tolerance     = 64 * std::numeric_limits<Precision>::epsilon();
    const Precision orthogonality = (basis_.transpose() * basis_ - Mat3::Identity()).norm();
    const Precision determinant   = basis_.determinant();

    // Validate that the supplied basis is a proper rotation
    logging::error(basis_.allFinite(),
        "RECTANGULAR: basis is not finite in system ", name);
    logging::error(orthogonality <= tolerance,
        "RECTANGULAR: basis is not orthonormal in system ", name);
    logging::error(std::abs(determinant - Precision(1)) <= tolerance,
        "RECTANGULAR: basis is not right-handed in system ", name);
}

/**
 * @brief Maps a global Cartesian point to local coordinates.
 *
 * For the orthonormal basis B, apply B.transpose(). There is no origin
 * subtraction, so positions rotate about the global origin just like vectors.
 *
 * @param point Global Cartesian point.
 * @return Local Cartesian coordinates.
 */
Vec3 RectangularSystem::to_local(const Vec3& point) const {
    return basis_.transpose() * point;
}

/**
 * @brief Maps a local Cartesian point to global coordinates.
 *
 * Apply the constant basis B with no spatial offset.
 *
 * @param point Local Cartesian coordinates.
 * @return Global Cartesian point.
 */
Vec3 RectangularSystem::to_global(const Vec3& point) const {
    return basis_ * point;
}

/**
 * @brief Returns the constant local basis.
 *
 * The evaluation position has no effect; the stored matrix contains local
 * unit directions as columns expressed in global Cartesian coordinates.
 *
 * @return Constant basis B with local unit directions as global columns.
 */
Basis RectangularSystem::basis(const Vec3&) const {
    return basis_;
}

/**
 * @brief Returns zero because the basis is independent of position.
 *
 * The Cartesian basis is independent of position, so d(B(x) v)/dx is zero
 * for every evaluation point and every choice of fixed local components.
 *
 * @return Zero 3x3 matrix.
 */
Mat3 RectangularSystem::vector_gradient(const Vec3&, const Vec3&) const {
    return Mat3::Zero();
}

/**
 * @brief Creates a rotated copy of the orientation.
 *
 * For a proper orthonormal rotation R, the new basis is R * B. The system has
 * no spatial origin and therefore ignores the translation. The source remains
 * unchanged and the copy retains its name.
 *
 * @param rotation Proper orthonormal global rotation.
 * @return Independent rotated coordinate-system definition.
 */
CoordinateSystem::Ptr RectangularSystem::transformed(const Mat3& rotation, const Vec3&) const {
    return std::make_shared<RectangularSystem>(name, Basis(rotation * basis_));
}

} // namespace fem::cos
