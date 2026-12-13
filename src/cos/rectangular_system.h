/**
 * @file rectangular_system.h
 * @brief Defines a constant right-handed Cartesian orientation.
 *
 * The coordinate-system subsystem uses RectangularSystem for a constant local
 * basis without a spatial origin. Constructors complete a right-handed triad
 * from one or two supplied directions or accept an already orthonormal basis.
 * Explicitly supplied directions must be finite and nondegenerate; a supplied
 * basis must be proper orthonormal. The definition stores only the basis matrix,
 * since its transpose provides the inverse transformation.
 *
 * Point mappings and vector component transformations are pure rotations about
 * the global origin. The basis does not depend on the evaluation position and
 * the spatial gradient of a vector with fixed local components is zero.
 * Consumers remain responsible for transforming their own tensors and DOFs.
 *
 * Rigid instance placement rotates the definition without applying translation.
 * General Euler rotations and their analytical derivatives are implemented
 * separately in math/euler.h for orientation-sensitive finite-element calculations.
 *
 * @see RectangularSystem
 * @see CoordinateSystem
 * @see math::euler
 *
 * @author Finn Eggers
 * @date 06.03.2025
 */

#pragma once

#include "coordinate_system.h"

namespace fem::cos {

/**
 * @brief Owns a constant right-handed orthonormal Cartesian orientation.
 *
 * The x direction anchors the frame. With two supplied directions, the
 * transverse part of y fixes the x-y plane and z = x cross y fixes handedness.
 * The one-axis overload completes the frame using an arbitrary orthogonal
 * direction, since no transverse orientation is prescribed.
 *
 * Directions must be finite and nonzero. Two explicitly supplied directions
 * must not be numerically collinear. A supplied basis must satisfy B^T B = I
 * and det(B) = +1 within working precision.
 *
 * Point mappings are pure rotations about the global origin. The local basis
 * is independent of position, its vector gradient is zero, and rigid placement
 * rotates the orientation without translating it.
 */
class RectangularSystem : public CoordinateSystem {
public:
    // Complete a frame from one direction, or anchor x and the x-y plane
    // using two non-collinear directions. Input lengths do not affect the frame.
    RectangularSystem(const std::string& name, const Vec3& x);
    RectangularSystem(const std::string& name, const Vec3& x, const Vec3& y);

    // Accept an already proper orthonormal basis with global unit directions
    // as columns. Invalid matrices are rejected rather than orthogonalized.
    RectangularSystem(const std::string& name, const Basis& basis);

    // Pure point rotations about the global origin: B^T * point and B * point.
    Vec3 to_local (const Vec3& point) const override;
    Vec3 to_global(const Vec3& point) const override;

    // The evaluation position is ignored because the basis is constant.
    Basis basis          (const Vec3& position) const override;
    Mat3  vector_gradient(const Vec3& position, const Vec3& components) const override;

    // Create an independent rotated orientation; translation is ignored.
    Ptr transformed(const Mat3& rotation, const Vec3& translation) const override;

private:
    // Right-handed unit directions as columns; the inverse is the transpose.
    Basis basis_;
};

} // namespace fem::cos
