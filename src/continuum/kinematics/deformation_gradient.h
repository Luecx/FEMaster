/**
 * @file deformation_gradient.h
 * @brief Declares the typed deformation gradient F = dx/dX.
 *
 * The deformation gradient is the central kinematic quantity of the continuum
 * library. It maps reference line elements dX onto current line elements
 * dx = F dX and is the only object through which stresses and strains are
 * pushed forward or pulled back between configurations. The same type is used
 * for the total gradient F, for the factors Fe and Fp of a multiplicative split
 * F = Fe Fp, and for the stretch tensors U and V of the polar decomposition.
 *
 * F is a general, non-symmetric second-order tensor and is therefore stored as a
 * full three-by-three matrix. Derived metrics and strain measures are obtained
 * through the conversion members declared here.
 *
 * @see deformation_gradient.cpp
 * @see cauchy_green_right.h
 * @see cauchy_green_left.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#pragma once

#include "../../core/types_eig.h"
#include "../../core/types_num.h"

namespace fem {

struct RightCauchyGreen;
struct LeftCauchyGreen;
struct GreenLagrangeStrain;
struct HenckyStrain;

/**
 * @brief General deformation gradient F mapping reference to current line elements.
 *
 * Default construction gives the identity, i.e. the undeformed state. The type
 * owns no history and performs no admissibility checks on construction; callers
 * that require det(F) > 0 validate it where the gradient is formed, because only
 * they can report the element or material point at which it failed.
 */
struct DeformationGradient {
    // Constructs the identity deformation gradient of the undeformed state
    DeformationGradient() = default;

    // Constructs from the full, generally non-symmetric tensor F
    explicit DeformationGradient(const Mat3& tensor);

    // Returns the stored tensor F by constant or mutable access
    [[nodiscard]] const Mat3&         tensor()                                          const;
    [[nodiscard]] Mat3&               tensor();

    // Returns the volume ratio J = det(F)
    [[nodiscard]] Precision           jacobian()                                        const;

    // Returns the inverse F^-1, which maps current back to reference line elements
    [[nodiscard]] Mat3                inverse()                                         const;

    // Returns the material metric C = F^T F
    [[nodiscard]] RightCauchyGreen    right_cauchy_green()                              const;

    // Returns the spatial metric b = F F^T
    [[nodiscard]] LeftCauchyGreen     left_cauchy_green()                               const;

    // Returns E = 0.5 * (F^T F - I) in the reference basis
    [[nodiscard]] GreenLagrangeStrain green_lagrange()                                  const;

    // Returns the directional derivative dE = sym(F^T dF) for an increment dF
    [[nodiscard]] GreenLagrangeStrain green_lagrange_increment(const Mat3& increment)   const;

    // Returns the material logarithmic strain H = 0.5 * ln(F^T F)
    [[nodiscard]] HenckyStrain        hencky()                                          const;

    // Multiplicative split F = Fe Fp; the supplied factor must be invertible
    [[nodiscard]] DeformationGradient elastic_part(const DeformationGradient& Fp)       const;
    [[nodiscard]] DeformationGradient plastic_part(const DeformationGradient& Fe)       const;

private:
    // Full deformation gradient F
    Mat3 tensor_{Mat3::Identity()};
};
};

} // namespace fem
