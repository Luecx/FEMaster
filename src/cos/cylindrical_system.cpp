/**
 * @file cylindrical_system.cpp
 * @brief Cylindrical point mappings, basis evaluation and vector gradients.
 * @author Finn Eggers
 * @date 06.03.2025
 */
#include "cylindrical_system.h"
#include "rectangular_system.h"

#include "../core/logging.h"

#include <cmath>
#include <limits>

namespace fem::cos {

/** @brief Constructs the origin and reference triad from three global points. */
CylindricalSystem::CylindricalSystem(const std::string& name,
                                     const Vec3& origin,
                                     const Vec3& r_point,
                                     const Vec3& theta_point)
    : CoordinateSystem(name), origin_(origin) {
    logging::error(origin.allFinite(), "CYLINDRICAL: invalid origin in system ", name);
    reference_basis_ = RectangularSystem(name, Vec3(r_point - origin),
        Vec3(theta_point - origin)).basis(Vec3::Zero());
}

/** @brief Returns the nonnegative radius, azimuth and axial coordinate. */
Vec3 CylindricalSystem::to_local(const Vec3& point) const {
    const Vec3 local = reference_basis_.transpose() * (point - origin_);
    const Precision radius = std::hypot(local.x(), local.y());
    const Precision theta = radius == 0 ? Precision(0) : std::atan2(local.y(), local.x());
    return Vec3(radius, theta, local.z());
}

/** @brief Reconstructs a global point from cylindrical coordinates. */
Vec3 CylindricalSystem::to_global(const Vec3& point) const {
    const Precision r = point.x();
    const Precision theta = point.y();
    return origin_ + reference_basis_ * Vec3(r * std::cos(theta), r * std::sin(theta), point.z());
}

/** @brief Evaluates the radial, tangential and axial unit directions at a global point. */
Basis CylindricalSystem::basis(const Vec3& position) const {
    const Vec3 local = reference_basis_.transpose() * (position - origin_);
    const Precision radius = std::hypot(local.x(), local.y());

    // Reject the axis, including points indistinguishable from it at working precision.
    logging::error(local.allFinite() && radius > 64 * std::numeric_limits<Precision>::epsilon() * local.stableNorm(),
        "CYLINDRICAL: basis is undefined on the axis of system ", name);

    const Precision c = local.x() / radius;
    const Precision s = local.y() / radius;

    Basis result;
    result.col(0) = c * reference_basis_.col(0) + s * reference_basis_.col(1);
    result.col(1) = -s * reference_basis_.col(0) + c * reference_basis_.col(1);
    result.col(2) = reference_basis_.col(2);
    return result;
}

/** @brief Differentiates a vector with fixed local cylindrical components. */
Mat3 CylindricalSystem::vector_gradient(const Vec3& position, const Vec3& components) const {
    const Basis axes = basis(position);
    const Precision radius = to_local(position).x();

    // dtheta/dx = e_theta / r; de_r/dtheta = e_theta; de_theta/dtheta = -e_r.
    const Vec3 derivative = components.x() * axes.col(1) - components.y() * axes.col(0);
    return derivative * (axes.col(1) / radius).transpose();
}

/** @brief Creates an independently rotated and translated cylindrical frame. */
CoordinateSystem::Ptr CylindricalSystem::transformed(const Mat3& rotation, const Vec3& translation) const {
    auto result = std::make_shared<CylindricalSystem>(*this);
    result->origin_ = rotation * origin_ + translation;
    logging::error(result->origin_.allFinite(), "CYLINDRICAL: invalid transformed origin in system ", name);
    result->reference_basis_ = RectangularSystem(name, Basis(rotation * reference_basis_)).basis(Vec3::Zero());
    return result;
}

} // namespace fem::cos
