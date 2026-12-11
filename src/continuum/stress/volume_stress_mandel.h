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
 * M shares the tensor storage of `VolumeStress` but hides every accessor that
 * presumes symmetry: the Voigt view and component-wise access are deleted, so
 * the full tensor is the only way to read or build it.
 *
 * @see volume_stress_mandel.cpp
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#pragma once

#include "volume_stress.h"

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
struct VolumeStressMandel : VolumeStress {
    // Constructs a zero Mandel stress
    VolumeStressMandel() = default;

    // Constructs from the full, generally non-symmetric tensor M, stored as supplied
    explicit VolumeStressMandel(const Mat3& tensor);

    // Symmetric-only accessors are meaningless for a non-symmetric tensor
    explicit VolumeStressMandel(const Vec6& voigt)             = delete;
    Precision  operator[](Component component) const           = delete;
    void       set(Component component, Precision value)       = delete;
    const Vec6 voigt() const                                   = delete;

    // Expresses the Mandel stress in another orthonormal basis
    [[nodiscard]] VolumeStressMandel    transformed(const cos::Basis& from_basis,
                                                    const cos::Basis& to_basis)                         const;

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
};

} // namespace fem
