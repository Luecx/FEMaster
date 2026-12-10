/**
 * @file volume_strain_green_lagrange.cpp
 * @brief Implements construction and conversion of Green-Lagrange strain.
 *
 * The implementation reuses the engineering-shear storage of `VolumeStrain`
 * while preserving the Green-Lagrange type across basis transformations, and
 * provides the inverse map back to the right Cauchy-Green metric.
 *
 * @see volume_strain_green_lagrange.h
 *
 * @author Finn Eggers
 * @date 10.12.2026
 */

#include "volume_strain_green_lagrange.h"

#include "../kinematics/right_cauchy_green.h"

namespace fem {

// Preserve the Green-Lagrange type for either supported representation
VolumeStrainGreenLagrange::VolumeStrainGreenLagrange(const Vec6& voigt)
    : VolumeStrain(voigt) {}

VolumeStrainGreenLagrange::VolumeStrainGreenLagrange(const Mat3& tensor)
    : VolumeStrain(tensor) {}

// Rotate reference strain without losing its Green-Lagrange type
VolumeStrainGreenLagrange VolumeStrainGreenLagrange::transformed(const cos::Basis& from_basis,
                                                                 const cos::Basis& to_basis) const {
    const Vec6 transformed = get_transformation_matrix(from_basis, to_basis) * voigt_;
    return VolumeStrainGreenLagrange(transformed);
}

/**
 * @brief Recovers the right Cauchy-Green metric from Green-Lagrange strain.
 *
 *     C = I + 2 E
 *
 * This is the exact inverse of `RightCauchyGreen::green_lagrange()`. The result
 * is symmetrized to remove round-off asymmetry, because constitutive models
 * subsequently feed C into symmetric eigen decompositions.
 *
 * @return Material metric C in the same reference basis as the strain.
 */
RightCauchyGreen VolumeStrainGreenLagrange::right_cauchy_green() const {
    // Add twice the strain tensor to the undeformed metric
    Mat3 metric = Mat3::Identity() + Precision(2) * tensor();

    // Enforce exact symmetry of the reconstructed metric
    metric = Precision(0.5) * (metric + metric.transpose());

    return RightCauchyGreen(metric);
}

} // namespace fem
