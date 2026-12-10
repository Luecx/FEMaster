/**
 * @file volume_strain.h
 * @brief Declares the common storage of three-dimensional strain measures.
 *
 * `VolumeStrain` stores a symmetric strain tensor in six-component Voigt form
 * with engineering shear strains, i.e. the shear entries are twice the tensor
 * components. This makes the strain vector work-conjugate to the physical-shear
 * stress vector of `VolumeStress`. The concrete strain measure is carried by the
 * derived types `VolumeStrainGreenLagrange` and `VolumeStrainHencky`, mirroring
 * how `VolumeStressPK2` and `VolumeStressCauchy` extend `VolumeStress`.
 *
 * Component access, tensor conversion and orthonormal basis transformations are
 * identical for all measures and therefore live here.
 *
 * @see volume_strain.cpp
 * @see volume_strain_green_lagrange.h
 * @see volume_strain_hencky.h
 *
 * @author Finn Eggers
 * @date 09.10.2026
 */

#pragma once

#include "../../core/types_eig.h"
#include "../../core/types_num.h"
#include "../../cos/coordinate_system.h"

namespace fem {

/**
 * @brief Common engineering-shear representation of a symmetric volume strain.
 *
 * The owned Voigt vector uses [E_xx, E_yy, E_zz, 2E_yz, 2E_xz, 2E_xy].
 * Tensor conversion and orthonormal basis transformations preserve this
 * engineering-shear convention and apply equally to total strains and their
 * increments or variations. The caller distinguishes these roles. Default
 * construction gives zero components without material history.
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

    // Constructs from a symmetric tensor, converting shear entries to engineering strains
    explicit VolumeStrain(const Mat3& tensor);

    // Returns a named Voigt component by mutable or constant access
    Precision& operator[](Component component);
    Precision  operator[](Component component) const;

    // Returns the engineering-strain Voigt vector by constant or mutable access
    [[nodiscard]] const Vec6& voigt() const;
    [[nodiscard]] Vec6&       voigt();

    // Converts the engineering-strain Voigt vector into a symmetric tensor
    [[nodiscard]] Mat3        tensor() const;

    // Expresses the strain components in another orthonormal basis
    [[nodiscard]] VolumeStrain transformed(const cos::Basis& from_basis,
                                           const cos::Basis& to_basis) const;

    // Builds the engineering-strain Voigt transformation matrix
    static Mat6 get_transformation_matrix(const cos::Basis& from_basis,
                                          const cos::Basis& to_basis);

protected:
    // [E_xx, E_yy, E_zz, 2E_yz, 2E_xz, 2E_xy], or their increments/variations
    Vec6 voigt_{Vec6::Zero()};
};

} // namespace fem
