/**
 * @file strain.h
 * @brief Declares the common storage of three-dimensional strain measures.
 *
 * `Strain` stores the symmetric strain tensor as a three-by-three matrix. The
 * six-component Voigt vector with engineering shear strains, whose shear
 * entries are twice the tensor components, is computed on demand and is
 * read-only. It is work-conjugate to the physical-shear stress vector of
 * `Stress`. The concrete strain measure is carried by the derived types
 * `GreenLagrangeStrain` and `HenckyStrain`, mirroring how `PK2Stress` and
 * `CauchyStress` extend `Stress`.
 *
 * Shell and truss material points use the same type. Their prescribed
 * components are set by the element or section; the remaining components follow
 * from the plane-stress or uniaxial-stress reduction of the material.
 *
 * With Order >= 1 the strain also carries its derivatives with respect to N
 * independent inputs. Derivative rows always use the engineering-shear Voigt
 * order, while the value stays the symmetric tensor.
 *
 * @see strain.inl
 * @see quantity.h
 * @see strain_green_lagrange.h
 * @see strain_hencky.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#pragma once

#include "../quantity.h"
#include "../quantity_fwd.h"
#include "../../cos/coordinate_system.h"

namespace fem::continuum {

/**
 * @brief Common tensor storage of a symmetric strain measure.
 *
 * The Voigt view uses [E_xx, E_yy, E_zz, 2E_yz, 2E_xz, 2E_xy]. Tensor storage,
 * component access and orthonormal basis transformations apply equally to
 * total strains and their increments or variations. The caller distinguishes
 * these roles. Default construction gives zero components without history.
 *
 * @tparam N Number of independent inputs of the derivatives.
 * @tparam Order Highest stored derivative: 0 value, 1 gradient, 2 Hessians.
 */
template<int N, int Order>
struct Strain : Quantity<6, N, Order, Mat3> {
    using Base = Quantity<6, N, Order, Mat3>;

    // Voigt component order, using engineering shear strains
    enum class Component : Index {
        XX      = 0,
        YY      = 1,
        ZZ      = 2,
        GammaYZ = 3,
        GammaXZ = 4,
        GammaXY = 5
    };

    // Constructs a zero strain
    Strain();

    // Constructs from [xx, yy, zz, gamma_yz, gamma_xz, gamma_xy]
    explicit Strain(const Vec6& voigt);

    // Constructs from a strain tensor, symmetrized on construction
    explicit Strain(const Mat3& tensor);

    // Returns a named Voigt component; shear components are engineering strains
    Precision operator[](Component component) const;

    // Writes a named Voigt component into both symmetric tensor entries. The
    // component becomes a constant, so its derivatives are set to zero.
    void      set(Component component, Precision value);

    // Returns the stored symmetric strain tensor
    [[nodiscard]] const Mat3& tensor() const;

    // Computes the read-only engineering-strain Voigt vector
    [[nodiscard]] const Vec6  voigt()  const;

    // Expresses the strain components in another orthonormal basis
    [[nodiscard]] Strain      transformed(const cos::Basis& from_basis,
                                          const cos::Basis& to_basis) const;

    // Builds the engineering-strain Voigt transformation matrix
    static Mat6 get_transformation_matrix(const cos::Basis& from_basis,
                                          const cos::Basis& to_basis);
};

} // namespace fem::continuum

#include "strain.inl"
