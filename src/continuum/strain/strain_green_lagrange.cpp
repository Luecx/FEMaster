/**
 * @file strain_green_lagrange.cpp
 * @brief Implements construction and conversion of Green-Lagrange strain.
 *
 * The implementation reuses the engineering-shear storage of `Strain`
 * while preserving the Green-Lagrange type across basis transformations, and
 * provides the inverse map back to the right Cauchy-Green metric.
 *
 * @see strain_green_lagrange.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#include "strain_green_lagrange.h"

#include "../kinematics/cauchy_green_right.h"

namespace fem {

// Builds Green-Lagrange strain from its engineering-shear Voigt vector.
GreenLagrangeStrain::GreenLagrangeStrain(const Vec6& voigt)
    : Strain(voigt) {}

// Builds Green-Lagrange strain from its tensor, symmetrized by the base.
GreenLagrangeStrain::GreenLagrangeStrain(const Mat3& tensor)
    : Strain(tensor) {}

/**
 * @brief Rotates the strain into another reference basis, E' = R E R^T, and
 * keeps the Green-Lagrange type.
 *
 * A rotation of the reference basis does not change the measure, only its
 * components.
 *
 * @param from_basis Orthonormal source basis, basis vectors as columns in global coordinates.
 * @param to_basis Orthonormal target basis, basis vectors as columns in global coordinates.
 * @return Green-Lagrange strain in the target basis.
 */
GreenLagrangeStrain GreenLagrangeStrain::transformed(const cos::Basis& from_basis,
                                                     const cos::Basis& to_basis) const {
    return GreenLagrangeStrain(Strain::transformed(from_basis, to_basis).tensor());
}

/**
 * @brief Recovers the material metric from Green-Lagrange strain.
 *
 * From the definition E = 0.5 * (C - I) follows directly
 *
 *     C = I + 2 E,
 *
 * the exact inverse of `RightCauchyGreen::green_lagrange()`. Because C must be
 * positive definite, not every E is admissible: a principal strain
 * E_i <= -0.5 would give a principal value c_i = 1 + 2 E_i <= 0, i.e. a line
 * element compressed to zero length.
 *
 * @return Material metric C in the same reference basis as the strain.
 */
RightCauchyGreen GreenLagrangeStrain::right_cauchy_green() const {
    // Add twice the strain tensor to the undeformed metric I
    Mat3 metric = Mat3::Identity() + Precision(2) * tensor();

    // E is stored symmetric, so this only guards against round-off before the
    // metric enters symmetric eigen decompositions
    metric = Precision(0.5) * (metric + metric.transpose());

    return RightCauchyGreen(metric);
}

/**
 * @brief Checks whether the strain yields a positive-definite metric C = I + 2E.
 */
bool GreenLagrangeStrain::is_valid() const {
    return right_cauchy_green().is_positive_definite();
}

} // namespace fem
