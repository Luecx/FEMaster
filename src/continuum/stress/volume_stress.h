/**
 * @file volume_stress.h
 * @brief Declares the common storage of three-dimensional stress measures.
 *
 * `VolumeStress` stores the full stress tensor as a three-by-three matrix. The
 * concrete measure is carried by the derived types `VolumeStressPK2`,
 * `VolumeStressCauchy`, `VolumeStressKirchhoff` and `VolumeStressMandel`.
 *
 * The tensor is the only stored representation. The six-component Voigt
 * vector [xx, yy, zz, yz, xz, xy] with physical shear stresses is computed on
 * demand for symmetric measures and is read-only, so the two representations
 * can never drift apart. Components are written through `set()`, which keeps
 * both symmetric entries consistent.
 *
 * Every volume stress measure, including those used at shell and truss
 * material points, is represented by this type. Reduced stress states such as
 * plane stress (S33 = 0) and uniaxial stress are full tensors with the
 * corresponding components equal to zero.
 *
 * @see volume_stress.cpp
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#pragma once

#include "../../core/types_eig.h"
#include "../../core/types_num.h"
#include "../../cos/coordinate_system.h"

namespace fem {

// Common tensor storage of a three-dimensional stress measure
struct VolumeStress {
    // Voigt component order using physical shear stresses
    enum class Component : Index {
        XX = 0,
        YY = 1,
        ZZ = 2,
        YZ = 3,
        XZ = 4,
        XY = 5
    };

    // Constructs a zero volume stress
    VolumeStress() = default;

    // Constructs from [xx, yy, zz, yz, xz, xy]
    explicit VolumeStress(const Vec6& voigt);

    // Constructs from a full stress tensor, stored as supplied
    explicit VolumeStress(const Mat3& tensor);

    // Returns a named Voigt component of the symmetric tensor
    Precision operator[](Component component) const;

    // Writes a named Voigt component into both symmetric tensor entries
    void      set(Component component, Precision value);

    // Returns the stored stress tensor
    [[nodiscard]] const Mat3& tensor() const;

    // Computes the read-only physical-shear Voigt vector of the symmetric tensor
    [[nodiscard]] const Vec6  voigt()  const;

    // Expresses the stress components in another orthonormal basis
    [[nodiscard]] VolumeStress transformed(const cos::Basis& from_basis,
                                           const cos::Basis& to_basis) const;

    // Builds the physical-shear Voigt transformation matrix for tangents
    static Mat6 get_transformation_matrix(const cos::Basis& from_basis,
                                          const cos::Basis& to_basis);

protected:
    // Full stress tensor
    Mat3 tensor_{Mat3::Zero()};
};

} // namespace fem
