/**
 * @file volume_strain.h
 * @brief Declares the common storage of three-dimensional strain measures.
 *
 * `VolumeStrain` stores the symmetric strain tensor as a three-by-three
 * matrix. The six-component Voigt vector with engineering shear strains, whose
 * shear entries are twice the tensor components, is computed on demand and is
 * read-only. It is work-conjugate to the physical-shear stress vector of
 * `VolumeStress`. The concrete strain measure is carried by the derived types
 * `VolumeStrainGreenLagrange` and `VolumeStrainHencky`, mirroring how
 * `VolumeStressPK2` and `VolumeStressCauchy` extend `VolumeStress`.
 *
 * Shell and truss material points use the same type. Their prescribed
 * components are set by the element or section; the remaining components follow
 * from the plane-stress or uniaxial-stress reduction of the material.
 *
 * @see volume_strain.cpp
 * @see volume_strain_green_lagrange.h
 * @see volume_strain_hencky.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#pragma once

#include "../../core/types_eig.h"
#include "../../core/types_num.h"
#include "../../cos/coordinate_system.h"

namespace fem {

/**
 * @brief Common tensor storage of a symmetric volume strain.
 *
 * The Voigt view uses [E_xx, E_yy, E_zz, 2E_yz, 2E_xz, 2E_xy]. Tensor storage,
 * component access and orthonormal basis transformations apply equally to
 * total strains and their increments or variations. The caller distinguishes
 * these roles. Default construction gives zero components without history.
 */
struct VolumeStrain {
    // Voigt component order, using engineering shear strains
    enum class Component : Index {
        XX      = 0,
        YY      = 1,
        ZZ      = 2,
        GammaYZ = 3,
        GammaXZ = 4,
        GammaXY = 5
    };

    // Constructs a zero volume strain
    VolumeStrain() = default;

    // Constructs from [xx, yy, zz, gamma_yz, gamma_xz, gamma_xy]
    explicit VolumeStrain(const Vec6& voigt);

    // Constructs from a strain tensor, symmetrized on construction
    explicit VolumeStrain(const Mat3& tensor);

    // Returns a named Voigt component; shear components are engineering strains
    Precision operator[](Component component) const;

    // Writes a named Voigt component into both symmetric tensor entries
    void      set(Component component, Precision value);

    // Returns the stored symmetric strain tensor
    [[nodiscard]] const Mat3& tensor() const;

    // Computes the read-only engineering-strain Voigt vector
    [[nodiscard]] const Vec6  voigt()  const;

    // Expresses the strain components in another orthonormal basis
    [[nodiscard]] VolumeStrain transformed(const cos::Basis& from_basis,
                                           const cos::Basis& to_basis) const;

    // Builds the engineering-strain Voigt transformation matrix
    static Mat6 get_transformation_matrix(const cos::Basis& from_basis,
                                          const cos::Basis& to_basis);

protected:
    // Symmetric strain tensor, or its increment/variation
    Mat3 tensor_{Mat3::Zero()};
};

} // namespace fem
