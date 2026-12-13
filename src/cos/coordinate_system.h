/**
 * @file coordinate_system.h
 * @brief Named coordinate systems and their local orthonormal bases.
 * @author Finn Eggers
 * @date 06.03.2025
 */
#pragma once

#include "../core/types_eig.h"
#include "../core/namable.h"

#include <memory>
#include <string>

namespace fem::cos {

// Columns are local unit directions expressed in global Cartesian coordinates.
using Basis = Mat3;

class CoordinateSystem : public fem::Namable {
public:
    using Ptr = std::shared_ptr<CoordinateSystem>;

    explicit CoordinateSystem(const std::string& name = "") : fem::Namable(name) {}
    virtual ~CoordinateSystem() = default;

    // Point mappings, not transformations of vector components.
    virtual Vec3 to_local(const Vec3& point) const = 0;
    virtual Vec3 to_global(const Vec3& point) const = 0;

    // Local orthonormal basis at a global Cartesian position.
    virtual Basis basis(const Vec3& position) const = 0;

    // Spatial Jacobian d(B(position) * components)/d(position) for fixed local components.
    virtual Mat3 vector_gradient(const Vec3& position, const Vec3& components) const = 0;

    // Independent copy under x' = rotation * x + translation; rotation must be proper orthonormal.
    virtual Ptr transformed(const Mat3& rotation, const Vec3& translation) const = 0;
};

} // namespace fem::cos
