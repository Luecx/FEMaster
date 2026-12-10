/**
 * @file volume_stress_mandel.h
 * @brief Declares the three-dimensional Mandel stress measure.
 *
 * Mandel stress M = C S = Fe^T tau Fe^-T is the stress measure that is
 * work-conjugate to the plastic velocity gradient in multiplicative
 * finite-strain plasticity. It lives in the intermediate configuration and is
 * the natural argument of yield functions and flow rules there. In general M is
 * not symmetric; it becomes symmetric when the elastic response is isotropic,
 * because C and S then commute.
 *
 * Unlike the other volume stress measures, M is therefore stored as a full
 * three-by-three matrix and does not derive from the symmetric Voigt storage of
 * `VolumeStress`.
 *
 * @see volume_stress_mandel.cpp
 *
 * @author Finn Eggers
 * @date 10.12.2026
 */

#pragma once

#include "../../core/types_eig.h"
#include "../../core/types_num.h"

namespace fem {

struct DeformationGradient;
struct RightCauchyGreen;
struct VolumeStressKirchhoff;
struct VolumeStressPK2;

/**
 * @brief Mandel stress in the intermediate configuration of a multiplicative split.
 *
 * Default construction gives the zero stress. The type owns no history; the
 * deviator and the J2 equivalent stress are provided because every yield
 * function formulated in Mandel stress needs them.
 */
struct VolumeStressMandel {
    // Constructs a zero Mandel stress
    VolumeStressMandel() = default;

    // Constructs from the full, generally non-symmetric tensor M
    explicit VolumeStressMandel(const Mat3& tensor);

    // Returns the stored tensor M by constant or mutable access
    [[nodiscard]] const Mat3& tensor() const;
    [[nodiscard]] Mat3&       tensor();

    // Returns the symmetric part sym(M) as Mandel stress
    [[nodiscard]] VolumeStressMandel    symmetric()                                                         const;

    // Returns dev(M) = M - tr(M) / 3 I
    [[nodiscard]] Mat3                  deviator()                                                          const;

    // Returns q = sqrt(3/2 dev(M) : dev(M))
    [[nodiscard]] Precision             equivalent()                                                        const;

    // Pushes forward to tau = Fe^-T M Fe^T with the elastic deformation gradient
    [[nodiscard]] VolumeStressKirchhoff to_kirchhoff(const DeformationGradient& elastic_deformation_gradient) const;

    // Converts to S = C^-1 M with the metric of the configuration M is defined in
    [[nodiscard]] VolumeStressPK2       to_pk2(const RightCauchyGreen& right_cauchy_green)                  const;

private:
    // Full Mandel stress tensor
    Mat3 tensor_{Mat3::Zero()};
};

} // namespace fem
