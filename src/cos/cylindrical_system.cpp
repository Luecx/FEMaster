/**
 * @file cylindrical_system.cpp
 * @brief Implements cylindrical point mappings, basis evaluation, gradients and placement.
 *
 * The coordinate-system implementation constructs an orthonormal reference triad
 * from the origin-relative defining directions using RectangularSystem. Point
 * mappings resolve transverse Cartesian projections into a radial norm and an
 * atan2 azimuth, and reconstruct global positions using the stored spatial origin.
 * The axial direction remains constant throughout the frame.
 *
 * Basis evaluation normalizes the transverse projections to obtain the sine
 * and cosine of the azimuth directly. The resulting radial, tangential and
 * axial unit directions are returned as global Cartesian columns. The basis
 * rejects points on or numerically indistinguishable from the cylinder axis.
 *
 * The spatial vector gradient differentiates these position-dependent directions
 * with the local vector components held constant. Its analytical expression
 * uses the azimuth gradient e_theta / r and supplies a Cartesian Jacobian for
 * follower-load linearization. Rigid placement copies the definition and
 * transforms the origin and reference triad directly, avoiding reconstruction
 * through translated defining points. Sections and other consumers handle
 * material and tensor transformations independently.
 *
 * @see CylindricalSystem
 * @see RectangularSystem
 * @see CoordinateSystem
 *
 * @author Finn Eggers
 * @date 06.03.2025
 */

#include "cylindrical_system.h"
#include "rectangular_system.h"

#include "../core/logging.h"

#include <cmath>
#include <limits>

namespace fem::cos {

/**
 * @brief Constructs the origin and reference triad from three global points.
 *
 * Subtract the origin from the radial and tangential defining points and
 * construct a proper orthonormal triad from these two directions using the
 * same validation and orthogonalization as RectangularSystem.
 *
 * @param name        Immutable definition identifier.
 * @param origin      Global Cartesian origin.
 * @param r_point     Point defining the reference radial direction.
 * @param theta_point Point defining the transverse plane and positive azimuth.
 */
CylindricalSystem::CylindricalSystem(const std::string& name,
                                     const Vec3& origin,
                                     const Vec3& r_point,
                                     const Vec3& theta_point)
    : CoordinateSystem(name),
      origin_         (origin) {
    // Origin-relative defining directions
    const Vec3 radial     = r_point     - origin;
    const Vec3 tangential = theta_point - origin;

    // Validate the origin; RectangularSystem validates the defining directions
    logging::error(origin.allFinite(),
        "CYLINDRICAL: origin is not finite in system ", name);

    // Build the right-handed reference triad from the defining directions
    reference_basis_ = RectangularSystem(name, radial, tangential).basis(Vec3::Zero());
}

/**
 * @brief Returns the nonnegative radius, azimuth and axial coordinate.
 *
 * Project the origin-relative position onto the reference triad. The radius
 * is the Euclidean norm of the transverse projections, not a signed projection
 * onto the reference radial axis. atan2 determines the azimuth in radians,
 * with zero selected when the computed radius is exactly zero.
 *
 * @param point Global Cartesian point.
 * @return Local coordinates (r, theta, z).
 */
Vec3 CylindricalSystem::to_local(const Vec3& point) const {
    // Resolve the origin-relative point in the reference triad
    const Vec3 local = reference_basis_.transpose() * (point - origin_);

    // Nonnegative radius from the transverse projections; the azimuth is fixed to zero on the axis
    const Precision radius = std::hypot(local.x(), local.y());
    const Precision theta  = radius == 0 ? Precision(0) : std::atan2(local.y(), local.x());
    return Vec3(radius, theta, local.z());
}

/**
 * @brief Reconstructs a global point from cylindrical coordinates.
 *
 * Convert (r, theta, z) into Cartesian components in the reference triad,
 * then rotate and translate them into the global frame.
 *
 * @param point Local cylindrical coordinates (r, theta, z), angle in radians.
 * @return Global Cartesian point.
 */
Vec3 CylindricalSystem::to_global(const Vec3& point) const {
    // Read radial distance and azimuth in the local representation
    const Precision r     = point.x();
    const Precision theta = point.y();

    // Form Cartesian components in the reference triad, then rotate and restore the origin
    return origin_ + reference_basis_ * Vec3(r * std::cos(theta), r * std::sin(theta), point.z());
}

/**
 * @brief Evaluates the radial, tangential and axial unit directions at a global point.
 *
 * Normalize the transverse projections to obtain cos(theta) and sin(theta)
 * directly, without evaluating the azimuth. Rotate the first two reference
 * directions and retain the axial direction. Reject points on or numerically
 * indistinguishable from the axis, where no unique transverse basis exists.
 *
 * @param position Global Cartesian evaluation point.
 * @return Local orthonormal directions as global Cartesian columns.
 */
Basis CylindricalSystem::basis(const Vec3& position) const {
    // Resolve the origin-relative point and its transverse distance from the axis
    const Vec3      local  = reference_basis_.transpose() * (position - origin_);
    const Precision radius = std::hypot(local.x(), local.y());

    // Reject invalid points and the axis, including points indistinguishable from it
    logging::error(local.allFinite(),
        "CYLINDRICAL: evaluation point is not finite in system ", name);
    logging::error(radius > 64 * std::numeric_limits<Precision>::epsilon() * local.stableNorm(),
        "CYLINDRICAL: basis is undefined on the axis of system ", name);

    // Cosine and sine of the azimuth from the normalized transverse projections
    const Precision c = local.x() / radius;
    const Precision s = local.y() / radius;

    // Rotate both transverse reference directions; the axial direction is constant
    Basis result;
    result.col(0) =  c * reference_basis_.col(0) + s * reference_basis_.col(1);
    result.col(1) = -s * reference_basis_.col(0) + c * reference_basis_.col(1);
    result.col(2) =  reference_basis_.col(2);
    return result;
}

/**
 * @brief Differentiates a vector with fixed local cylindrical components.
 *
 * For a local vector v = (v_r, v_theta, v_z), the global vector is
 * w = v_r * e_r + v_theta * e_theta + v_z * e_z. Only the transverse basis
 * directions vary with position. Their azimuth derivatives are e_theta
 * and -e_r, respectively, and grad(theta) = e_theta / r. By the chain rule,
 * the spatial Jacobian is (v_r * e_theta - v_theta * e_r) * e_theta^T / r.
 * Its rows are global vector components and columns are global coordinates.
 * The basis evaluation rejects the singular axis before division by r.
 *
 * @param position   Global Cartesian evaluation point.
 * @param components Fixed local radial, tangential and axial vector components.
 * @return Spatial Jacobian of the corresponding global vector.
 */
Mat3 CylindricalSystem::vector_gradient(const Vec3& position, const Vec3& components) const {
    // Evaluate the basis, which rejects the axis, and the transverse radius
    const Basis     axes   = basis(position);
    const Precision radius = to_local(position).x();

    // dtheta/dx = e_theta / r; de_r/dtheta = e_theta; de_theta/dtheta = -e_r.
    // Chain rule: dw/dx = (v_r * e_theta - v_theta * e_r) * (e_theta / r)^T.
    const Vec3 derivative = components.x() * axes.col(1) - components.y() * axes.col(0);
    return derivative * (axes.col(1) / radius).transpose();
}

/**
 * @brief Creates an independently rotated and translated cylindrical frame.
 *
 * Apply the rigid placement to the origin and rotate the reference triad.
 * Copy the original definition first to preserve its name and avoid changing
 * any consumers sharing the source. Store the rotated triad directly rather
 * than reconstructing it by subtracting nearby translated points.
 *
 * @param rotation    Proper orthonormal global rotation.
 * @param translation Global translation.
 * @return Independent transformed coordinate-system definition.
 */
CoordinateSystem::Ptr CylindricalSystem::transformed(const Mat3& rotation, const Vec3& translation) const {
    // Copy the definition to retain the name and leave shared consumers unchanged
    auto result = std::make_shared<CylindricalSystem>(*this);

    // Place the spatial origin under the rigid transformation
    result->origin_ = rotation * origin_ + translation;
    logging::error(result->origin_.allFinite(),
        "CYLINDRICAL: invalid transformed origin in system ", name);

    // Rotate the reference triad directly; RectangularSystem validates the result
    result->reference_basis_ = RectangularSystem(name, Basis(rotation * reference_basis_)).basis(Vec3::Zero());
    return result;
}

} // namespace fem::cos
