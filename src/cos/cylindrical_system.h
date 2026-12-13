/**
 * @file cylindrical_system.h
 * @brief Defines a cylindrical frame with a spatial origin and rotating basis.
 *
 * The coordinate-system subsystem uses CylindricalSystem to orient material axes,
 * loads and constraints by azimuth around an axial direction. The definition
 * stores a global origin and an orthonormal reference triad; the evaluated
 * radial and tangential directions rotate with the local angle. Constitutive
 * and tensor transformations remain responsibilities of sections and other
 * consumers of CoordinateSystem.
 *
 * Point mappings use local (r, theta, z) with theta in radians and r equal to
 * the nonnegative transverse distance from the cylinder axis. Reconstruction
 * includes the stored spatial origin. Basis evaluation takes a global Cartesian
 * position and returns physical unit directions rather than coordinate derivatives.
 *
 * The azimuth is undefined on the cylinder axis, where basis evaluation and
 * vector gradients cannot provide a unique transverse frame. Away from this
 * singularity the analytical vector gradient accounts for the variation of
 * radial and tangential directions, as required by follower-load tangents.
 * Rigid placement rotates the reference triad and transforms the origin.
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
    Vec3 to_local (const Vec3& point) const override;
    Vec3 to_global(const Vec3& point) const override;

    // Evaluate radial, tangential and axial unit directions at a global point.
    // The basis and the gradient of a vector expressed in it are undefined
    // on the cylinder axis, where no unique azimuth exists.
    Basis basis          (const Vec3& position) const override;
    Mat3  vector_gradient(const Vec3& position, const Vec3& components) const override;

    // Rotate the reference directions and rotate/translate the spatial origin.
    Ptr transformed(const Mat3& rotation, const Vec3& translation) const override;

private:
    // Spatial origin in global Cartesian coordinates.
    Vec3  origin_;

    // Right-handed unit directions at theta = 0, expressed as global columns.
    Basis reference_basis_;
};

} // namespace fem::cos
