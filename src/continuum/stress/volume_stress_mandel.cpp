/**
 * @file volume_stress_mandel.cpp
 * @brief Implements Mandel stress invariants and conversions.
 *
 * The deviator and equivalent stress are written exactly as the J2 return map
 * uses them. Conversions back to Kirchhoff and PK2 stress are the inverses of
 * `VolumeStressKirchhoff::to_mandel()` and `VolumeStressPK2::to_mandel()`.
 *
 * @see volume_stress_mandel.h
 *
 * @author Finn Eggers
 * @date 10.12.2026
 */

#include "volume_stress_mandel.h"

#include "volume_stress_kirchhoff.h"
#include "volume_stress_pk2.h"
#include "../kinematics/deformation_gradient.h"
#include "../kinematics/right_cauchy_green.h"

#include <Eigen/LU>

#include <algorithm>
#include <cmath>

namespace fem {

// Store the supplied tensor as given; no symmetry is assumed
VolumeStressMandel::VolumeStressMandel(const Mat3& tensor)
    : tensor_(tensor) {}

// Expose the full tensor for return-map algebra
const Mat3& VolumeStressMandel::tensor() const {
    return tensor_;
}

Mat3& VolumeStressMandel::tensor() {
    return tensor_;
}

/**
 * @brief Returns the symmetric part of the Mandel stress.
 *
 *     sym(M) = 0.5 * (M + M^T)
 *
 * For isotropic elasticity M is symmetric analytically; this removes the
 * round-off asymmetry of the product C S before yield and flow are evaluated.
 *
 * @return Symmetric part of the stored tensor.
 */
VolumeStressMandel VolumeStressMandel::symmetric() const {
    return VolumeStressMandel(Mat3(Precision(0.5) * (tensor_ + tensor_.transpose())));
}

/**
 * @brief Returns the deviatoric part of the Mandel stress.
 *
 *     dev(M) = M - tr(M) / 3 I
 *
 * @return Trace-free part of the stored tensor.
 */
Mat3 VolumeStressMandel::deviator() const {
    // Remove the hydrostatic part from the diagonal
    return tensor_ - (tensor_.trace() / Precision(3)) * Mat3::Identity();
}

/**
 * @brief Returns the J2 equivalent stress of the Mandel stress.
 *
 *     q = sqrt(3/2 dev(M) : dev(M))
 *
 * The double contraction runs over all nine components, so the definition stays
 * valid for non-symmetric M. The radicand is clamped at zero against round-off.
 *
 * @return Von Mises equivalent stress in the intermediate configuration.
 */
Precision VolumeStressMandel::equivalent() const {
    const Mat3 deviatoric = deviator();

    // Contract the deviator with itself component by component
    const Precision contraction = (deviatoric.array() * deviatoric.array()).sum();

    return std::sqrt(std::max(Precision(0), Precision(1.5) * contraction));
}

/**
 * @brief Pushes Mandel stress forward to Kirchhoff stress.
 *
 *     tau = Fe^-T M Fe^T
 *
 * This is the exact inverse of `VolumeStressKirchhoff::to_mandel()`. The result
 * is symmetric analytically and is symmetrized against round-off.
 *
 * @param elastic_deformation_gradient Elastic deformation gradient Fe.
 * @return Kirchhoff stress in the current configuration.
 */
VolumeStressKirchhoff VolumeStressMandel::to_kirchhoff(const DeformationGradient& elastic_deformation_gradient) const {
    const Mat3& Fe         = elastic_deformation_gradient.tensor();
    const Mat3  Fe_inverse = elastic_deformation_gradient.inverse();

    // Undo the contraction with Fe^T on the first and Fe^-T on the second index
    Mat3 kirchhoff = Fe_inverse.transpose() * tensor_ * Fe.transpose();
    kirchhoff      = Precision(0.5) * (kirchhoff + kirchhoff.transpose());

    return VolumeStressKirchhoff(kirchhoff);
}

/**
 * @brief Converts Mandel stress to PK2 stress.
 *
 *     S = C^-1 M
 *
 * C is the right Cauchy-Green metric of the configuration in which M is defined,
 * i.e. Ce for the intermediate configuration. This is the exact inverse of
 * `VolumeStressPK2::to_mandel()`. The result is symmetrized against round-off.
 *
 * @param right_cauchy_green Metric C of the configuration the stress lives in.
 * @return PK2 stress of the same configuration.
 */
VolumeStressPK2 VolumeStressMandel::to_pk2(const RightCauchyGreen& right_cauchy_green) const {
    // Remove the metric contraction from the Mandel stress
    Mat3 pk2 = right_cauchy_green.inverse() * tensor_;
    pk2      = Precision(0.5) * (pk2 + pk2.transpose());

    return VolumeStressPK2(pk2);
}

} // namespace fem
