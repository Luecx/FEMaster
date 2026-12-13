/**
 * @file cylindrical_system.h
 * @brief Cylindrical coordinates and position-dependent unit directions.
 * @author Finn Eggers
 * @date 06.03.2025
 */
#pragma once

#include "coordinate_system.h"

namespace fem::cos {

class CylindricalSystem : public CoordinateSystem {
public:
    // Three points define the origin, reference radial direction and transverse plane.
    CylindricalSystem(const std::string& name, const Vec3& origin, const Vec3& r_point, const Vec3& theta_point);

    // Local coordinates are (radius, azimuth in radians, axial distance).
    Vec3 to_local(const Vec3& point) const override;
    Vec3 to_global(const Vec3& point) const override;

    // The azimuth-dependent basis and its gradient are undefined on the cylinder axis.
    Basis basis(const Vec3& position) const override;
    Mat3 vector_gradient(const Vec3& position, const Vec3& components) const override;

    Ptr transformed(const Mat3& rotation, const Vec3& translation) const override;

private:
    Vec3 origin_;
    Basis reference_basis_;
};

} // namespace fem::cos
