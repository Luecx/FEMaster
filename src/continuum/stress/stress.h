/**
 * @file stress.h
 * @brief Declares the common storage of three-dimensional stress measures.
 *
 * `Stress` stores the six physical-shear Voigt components
 * [xx, yy, zz, yz, xz, xy]. The concrete symmetric measure is carried by the
 * derived types `PK2Stress`, `CauchyStress` and `KirchhoffStress`.
 * `MandelStress` is in general not symmetric and stores nine components of its
 * own instead.
 *
 * The Voigt vector is the only stored representation. The tensor is
 * reconstructed on demand, so the two representations can never drift apart.
 *
 * Every symmetric stress measure, including those used at shell and truss
 * material points, is represented by this type. Reduced stress states such as
 * plane stress (S33 = 0) and uniaxial stress use the same vector with the
 * corresponding components equal to zero.
 *
 * @see stress.cpp
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#pragma once

#include "../quantity.h"
#include "../../cos/coordinate_system.h"

namespace fem {

/**
 * @brief Common vector storage of symmetric stress measures.
 *
 * Provides named component access, tensor reconstruction, basis rotation and
 * the Voigt transformation matrix for tangents. Tensors are symmetrized on
 * construction. Default construction gives the zero stress; the type owns no
 * material history.
 */
struct Stress : continuum::Quantity<6> {
    // Voigt component order using physical shear stresses
    enum class Component : Index {
        XX = 0,
        YY = 1,
        ZZ = 2,
        YZ = 3,
        XZ = 4,
        XY = 5
    };

    // Constructs a zero stress
    Stress();

    // Constructs from [xx, yy, zz, yz, xz, xy]
    explicit Stress(const Vec6& voigt);

    // Constructs from a stress tensor, symmetrized on construction
    explicit Stress(const Mat3& tensor);

    // Returns a named Voigt component of the symmetric tensor
    Precision operator[](Component component) const;

    // Writes a named Voigt component
    void      set(Component component, Precision value);

    // Reconstructs the symmetric stress tensor
    [[nodiscard]] Mat3 tensor() const;

    // Returns the stored physical-shear Voigt vector
    [[nodiscard]] const Vec6 voigt()  const;

    // Expresses the stress components in another orthonormal basis
    [[nodiscard]] Stress      transformed(const cos::Basis& from_basis,
                                          const cos::Basis& to_basis) const;

    // Builds the physical-shear Voigt transformation matrix for tangents
    static Mat6 get_transformation_matrix(const cos::Basis& from_basis,
                                          const cos::Basis& to_basis);
};

} // namespace fem
