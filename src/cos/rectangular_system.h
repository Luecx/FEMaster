/**
 * @file rectangular_system.h
 * @brief Constant right-handed Cartesian orientation.
 * @author Finn Eggers
 * @date 06.03.2025
 */
#pragma once

#include "coordinate_system.h"

namespace fem::cos {

class RectangularSystem : public CoordinateSystem {
public:
    // Complete a frame from one direction, or from two non-collinear directions.
    RectangularSystem(const std::string& name, const Vec3& x);
    RectangularSystem(const std::string& name, const Vec3& x, const Vec3& y);

    // Accept an already proper orthonormal basis.
    RectangularSystem(const std::string& name, const Basis& basis);

    Vec3 to_local(const Vec3& point) const override;
    Vec3 to_global(const Vec3& point) const override;
    Basis basis(const Vec3& position) const override;
    Mat3 vector_gradient(const Vec3& position, const Vec3& components) const override;

    // Orientation only: translation does not affect the definition.
    Ptr transformed(const Mat3& rotation, const Vec3& translation) const override;

private:
    Basis basis_;
};

} // namespace fem::cos
