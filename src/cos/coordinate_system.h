/**
 * @file coordinate_system.h
 * @brief Defines the common interface for local geometric coordinate systems.
 *
 * The coordinate-system subsystem supplies point mappings and local orthonormal
 * bases for material orientations, loads and constraint transformations. Basis
 * columns are local unit directions expressed in global Cartesian coordinates.
 * Sections and constraints apply these bases to their own vectors, tensors and DOFs.
 *
 * Point mappings use the concrete local coordinate representation, whereas
 * basis evaluation and vector gradients take global Cartesian positions. The
 * distinction is important for curvilinear systems, in which local point
 * coordinates are not Cartesian vector components. The spatial gradient of a
 * vector with fixed local components supports consistent follower-load tangents.
 *
 * Coordinate systems are persistent definitions independent of model compilation.
 * An instance placement creates an independent transformed definition instead of
 * modifying a shared source. Concrete systems determine whether a spatial origin
 * or only an orientation belongs to their definition.
 *
 * @see CoordinateSystem
 * @see RectangularSystem
 * @see CylindricalSystem
 *
 * @author Finn Eggers
 * @date 06.03.2025
 */

#pragma once

#include "../core/types_eig.h"
#include "../core/namable.h"

#include <memory>
#include <string>

namespace fem::cos {

// Local unit directions expressed in global Cartesian coordinates as columns.
using Basis = Mat3;

/**
 * @brief Named polymorphic interface for point mappings and local bases.
 *
 * The base owns only its immutable name through fem::Namable. Derived systems own
 * their geometric definition and implement point mappings, basis evaluation and
 * copying under rigid placement. Definitions carry no constitutive history or
 * solver state and are shared through Ptr without mutation during evaluation.
 *
 * For B = basis(position), columns are the local unit directions in global
 * Cartesian coordinates. Thus B maps local vector components to global components
 * and B.transpose() maps global vector components to local components. Point
 * mappings additionally depend on the concrete coordinate representation and its
 * origin; cylindrical point coordinates are not vector components in this basis.
 */
class CoordinateSystem : public fem::Namable {
public:
    // Shared ownership of persistent coordinate-system definitions referenced by
    // sections and other model entities. Multiple consumers may reuse the same
    // definition; const evaluation does not modify its geometric data.
    using Ptr = std::shared_ptr<CoordinateSystem>;

    // Construction and polymorphic destruction.
    explicit CoordinateSystem(const std::string& name = "") : fem::Namable(name) {}
    virtual ~CoordinateSystem() = default;

    // Point mappings between global Cartesian and concrete local coordinates.
    // to_local() expresses a global point in the local representation; to_global()
    // reconstructs a global point and includes any spatial origin. Rectangular
    // systems use Cartesian components; cylindrical systems use radial/angular/
    // axial coordinates with angles in radians. A global point round-trips through
    // local coordinates up to numerical precision; the angular representation
    // is not unique. Vector and tensor components are transformed using basis().
    virtual Vec3 to_local (const Vec3& point) const = 0;
    virtual Vec3 to_global(const Vec3& point) const = 0;

    // Evaluate the orthonormal local basis at a global Cartesian position.
    // The returned columns are local unit directions expressed in global Cartesian
    // coordinates: B maps local vector components to global components, and
    // B.transpose() performs the reverse mapping. Rectangular bases are constant;
    // cylindrical radial/tangential directions depend on the position's azimuth
    // and are undefined on the cylinder axis.
    virtual Basis basis(const Vec3& position) const = 0;

    // Spatial gradient of a vector with fixed local components, d(B(x) v)/dx,
    // evaluated at a global Cartesian point x. Entry (i, j) is the derivative
    // of global vector component i with respect to global coordinate j. This is
    // the contraction of the third-order basis gradient with the local vector v.
    // Follower loads defined in a position-dependent basis use this derivative
    // for their analytic load tangent. Position-independent bases return zero.
    virtual Mat3 vector_gradient(const Vec3& position, const Vec3& components) const = 0;

    // Create an independent definition under the rigid instance placement
    // x' = rotation * x + translation, retaining the name and leaving this object
    // unchanged. rotation must be proper orthonormal. Unit directions rotate;
    // a spatial origin also translates. Orientation-only systems ignore translation.
    // The returned shared pointer owns the newly created concrete definition.
    virtual Ptr transformed(const Mat3& rotation, const Vec3& translation) const = 0;
};

} // namespace fem::cos
