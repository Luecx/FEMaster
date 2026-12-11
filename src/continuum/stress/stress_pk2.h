/**
 * @file stress_pk2.h
 * @brief Declares the three-dimensional second Piola-Kirchhoff stress measure.
 *
 * PK2 stress is defined in the reference configuration and is energetically
 * conjugate to Green-Lagrange strain. The type can be transformed between
 * material bases, pushed forward to Cauchy or Kirchhoff stress, converted to
 * Mandel stress with the material metric, and pulled back through a further
 * deformation gradient, for example from the intermediate configuration of a
 * multiplicative split to the reference configuration.
 *
 * @see stress_pk2.cpp
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#pragma once

#include "stress.h"
#include "stress_cauchy.h"

namespace fem {

struct DeformationGradient;
struct RightCauchyGreen;
struct KirchhoffStress;
struct MandelStress;

/**
 * @brief Second Piola-Kirchhoff stress in the reference configuration.
 *
 * S is the work-conjugate partner of Green-Lagrange strain and the stress that
 * every material model of FEMaster returns. It is symmetric. Push-forward to
 * Cauchy and Kirchhoff stress requires the deformation gradient, conversion to
 * Mandel stress the metric of the configuration S lives in, and `pull_back()`
 * maps an intermediate PK2 stress onto the reference configuration.
 * `cauchy_increment()` provides the directional derivative of the push-forward
 * used by linearized stress recovery.
 */
struct PK2Stress : Stress {
    // Constructs a zero PK2 stress
    PK2Stress() = default;

    // Constructs from the physical-shear Voigt representation
    explicit PK2Stress(const Vec6& voigt);

    // Constructs from a PK2 stress tensor, symmetrized on construction
    explicit PK2Stress(const Mat3& tensor);

    // Expresses the PK2 stress in another reference basis
    [[nodiscard]] PK2Stress       transformed(const cos::Basis& from_basis,
                                              const cos::Basis& to_basis)                       const;

    // Pushes forward to sigma = F S F^T / J
    [[nodiscard]] CauchyStress    to_cauchy(const DeformationGradient& deformation_gradient)    const;

    // Returns the directional derivative d(F S F^T / J) for increments dF and dS
    [[nodiscard]] CauchyStress    cauchy_increment(const DeformationGradient& deformation_gradient,
                                                   const Mat3&                deformation_increment,
                                                   const PK2Stress&           stress_increment) const;

    // Pushes forward to tau = F S F^T
    [[nodiscard]] KirchhoffStress to_kirchhoff(const DeformationGradient& deformation_gradient) const;

    // Converts to M = C S using the metric of the configuration S is defined in
    [[nodiscard]] MandelStress    to_mandel(const RightCauchyGreen& right_cauchy_green)         const;

    // Pulls back through a further mapping, S_0 = F^-1 S F^-T
    [[nodiscard]] PK2Stress       pull_back(const DeformationGradient& deformation_gradient)    const;
};

} // namespace fem
