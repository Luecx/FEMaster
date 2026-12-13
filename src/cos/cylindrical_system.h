/**
 * @file cylindrical_system.h
 * @brief Defines a cylindrical frame with a spatial origin and rotating basis.
 *
 * CylindricalSystem stores a global origin and a reference orthonormal triad.
 * Point coordinates are (r, theta, z), with nonnegative radial distance and
 * angles in radians. Radial and tangential basis directions vary with azimuth.
 * Constitutive and tensor transformations remain the responsibility of consumers.
 *
 * @see CylindricalSystem
 * @see CoordinateSystem
 *
 * @author Finn Eggers
 * @date 06.03.2025
 */
#pragma once

#include "coordinate_system.h"

namespace fem::cos {

/**
 * @brief Owns the spatial origin and reference triad of a cylindrical frame.
 *
 * The vector r_point - origin defines the radial direction at theta = 0.
 * The transverse component of theta_point - origin defines the reference
 * tangential direction. Their cross product completes the right-handed triad.
 * The defining points must be finite and the directions nonzero and non-collinear.
 *
 * With reference directions a, b and c, the radial and tangential unit
 * directions at theta are cos(theta)*a + sin(theta)*b and
 * -sin(theta)*a + cos(theta)*b. The axial direction c is constant.
 *
 * Point reconstruction uses origin + r * e_r(theta) + z * e_z. On the cylinder
 * axis the azimuth is geometrically undefined; point mappings remain possible,
 * but the position-dependent basis and its gradient reject points on or
 * numerically indistinguishable from the axis.
 *
 * Rigid placement rotates the reference triad and rotates/translates the origin
 * while retaining the name and leaving the source definition unchanged.
 */
class CylindricalSystem : public CoordinateSystem {
public:
    // Three global points define the origin, reference radial direction and
    // transverse plane. The resulting axis is normal to that plane.
    CylindricalSystem(const std::string& name, const Vec3& origin, const Vec3& r_point, const Vec3& theta_point);

    // Local coordinates are (radius, azimuth in radians, axial distance).
    // to_local() uses atan2 for the azimuth, and to_global() reconstructs
    // the Cartesian position including the spatial origin.
    Vec3 to_local(const Vec3& point) const override;
    Vec3 to_global(const Vec3& point) const override;

    // Evaluate radial, tangential and axial unit directions at a global point.
    // The basis and the gradient of a vector expressed in it are undefined
    // on the cylinder axis, where no unique azimuth exists.
    Basis basis(const Vec3& position) const override;
    Mat3 vector_gradient(const Vec3& position, const Vec3& components) const override;

    // Rotate the reference directions and rotate/translate the spatial origin.
    Ptr transformed(const Mat3& rotation, const Vec3& translation) const override;

private:
    // Spatial origin in global Cartesian coordinates.
    Vec3 origin_;

    // Right-handed unit directions at theta = 0, expressed as global columns.
    Basis reference_basis_;
};

} // namespace fem::cos
