/**
 * @file volume_stress_pk2.cpp
 * @brief Implements PK2 stress transformations and conversions.
 *
 * PK2 components can be rotated between reference bases, pushed forward to the
 * spatial Cauchy and Kirchhoff measures, converted to Mandel stress and pulled
 * back through a further deformation gradient. Every conversion that returns a
 * symmetric measure symmetrizes the tensor product explicitly, so round-off
 * asymmetry is averaged instead of being decided by the Voigt extraction.
 *
 * @see volume_stress_pk2.h
 *
 * @author Finn Eggers
 * @date 10.12.2026
 */

#include "volume_stress_pk2.h"

#include "volume_stress_kirchhoff.h"
#include "volume_stress_mandel.h"
#include "../kinematics/deformation_gradient.h"
#include "../kinematics/right_cauchy_green.h"

#include <Eigen/LU>

namespace fem {

// Preserve the PK2 type for either supported representation
VolumeStressPK2::VolumeStressPK2(const Vec6& voigt)
    : VolumeStress(voigt) {}

VolumeStressPK2::VolumeStressPK2(const Mat3& tensor)
    : VolumeStress(tensor) {}

// Rotate material stress without losing its PK2-stress type
VolumeStressPK2 VolumeStressPK2::transformed(const cos::Basis& from_basis,
                                             const cos::Basis& to_basis) const {
    const Vec6 transformed = get_transformation_matrix(from_basis, to_basis) * voigt_;
    return VolumeStressPK2(transformed);
}

/**
 * @brief Pushes PK2 stress forward to Cauchy stress.
 *
 *     sigma = F S F^T / J,    J = det(F)
 *
 * @param deformation_gradient Deformation gradient F of the current state.
 * @return True stress in the current configuration.
 */
VolumeStressCauchy VolumeStressPK2::to_cauchy(const DeformationGradient& deformation_gradient) const {
    const Mat3&     F           = deformation_gradient.tensor();
    const Precision determinant = deformation_gradient.jacobian();

    // Push the reference stress forward and divide by the volume ratio
    Mat3 cauchy = F * tensor() * F.transpose() / determinant;
    cauchy      = Precision(0.5) * (cauchy + cauchy.transpose());

    return VolumeStressCauchy(cauchy);
}

/**
 * @brief Pushes PK2 stress forward to Kirchhoff stress.
 *
 *     tau = F S F^T
 *
 * Kirchhoff stress is the volume-weighted Cauchy stress, tau = J sigma, and
 * therefore needs no division by the volume ratio.
 *
 * @param deformation_gradient Deformation gradient F of the current state.
 * @return Kirchhoff stress in the current configuration.
 */
VolumeStressKirchhoff VolumeStressPK2::to_kirchhoff(const DeformationGradient& deformation_gradient) const {
    const Mat3& F = deformation_gradient.tensor();

    // Push the reference stress forward without volume scaling
    Mat3 kirchhoff = F * tensor() * F.transpose();
    kirchhoff      = Precision(0.5) * (kirchhoff + kirchhoff.transpose());

    return VolumeStressKirchhoff(kirchhoff);
}

/**
 * @brief Converts PK2 stress to Mandel stress.
 *
 *     M = C S
 *
 * C must be the right Cauchy-Green metric of the configuration in which S is
 * defined. For the total deformation this is C = F^T F; for the intermediate
 * configuration of a multiplicative split F = Fe Fp it is Ce = Fe^T Fe with the
 * intermediate PK2 stress Se. The result equals Fe^T tau Fe^-T and is in general
 * not symmetric, so no symmetrization is applied here.
 *
 * @param right_cauchy_green Metric C of the configuration the stress lives in.
 * @return Mandel stress of the same configuration.
 */
VolumeStressMandel VolumeStressPK2::to_mandel(const RightCauchyGreen& right_cauchy_green) const {
    // Contract the metric with the PK2 stress
    return VolumeStressMandel(Mat3(right_cauchy_green.tensor() * tensor()));
}

/**
 * @brief Pulls PK2 stress back through a further deformation gradient.
 *
 *     S_0 = F^-1 S F^-T
 *
 * F maps the reference configuration of the result onto the configuration in
 * which the stored stress is defined. In finite plasticity with F = Fe Fp, the
 * intermediate stress Se is pulled back with Fp to the reference PK2 stress.
 *
 * @param deformation_gradient Mapping F from the target onto the source configuration.
 * @return PK2 stress in the reference configuration of F.
 */
VolumeStressPK2 VolumeStressPK2::pull_back(const DeformationGradient& deformation_gradient) const {
    const Mat3 F_inverse = deformation_gradient.inverse();

    // Pull both stress indices back with the inverse mapping
    Mat3 pulled_back = F_inverse * tensor() * F_inverse.transpose();
    pulled_back      = Precision(0.5) * (pulled_back + pulled_back.transpose());

    return VolumeStressPK2(pulled_back);
}

} // namespace fem
