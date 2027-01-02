/**
 * @file strain_hencky.inl
 * @brief Implements construction and conversion of Hencky strain.
 *
 * The implementation reuses the engineering-shear storage of `Strain`
 * while preserving the Hencky type across basis transformations. The inverse
 * map back to the right Cauchy-Green metric uses the spectral matrix
 * exponential and is implemented in the source file.
 *
 * @see strain_hencky.h
 * @see strain_hencky.cpp
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#pragma once

namespace fem::continuum {

// Builds Hencky strain from its engineering-shear Voigt vector.
template<int N, int Order>
HenckyStrain<N, Order>::HenckyStrain(const Vec6& voigt)
    : Base(voigt) {}

// Builds Hencky strain from its tensor, symmetrized by the base.
template<int N, int Order>
HenckyStrain<N, Order>::HenckyStrain(const Mat3& tensor)
    : Base(tensor) {}

/**
 * @brief Rotates the strain into another reference basis, H' = R H R^T, and
 * keeps the Hencky type.
 *
 * Because the matrix logarithm commutes with rotations, ln(R C R^T) = R ln(C)
 * R^T, rotating H is the same as taking the logarithm of the rotated metric.
 *
 * @param from_basis Orthonormal source basis, basis vectors as columns in global coordinates.
 * @param to_basis Orthonormal target basis, basis vectors as columns in global coordinates.
 * @return Hencky strain in the target basis.
 */
template<int N, int Order>
HenckyStrain<N, Order> HenckyStrain<N, Order>::transformed(const cos::Basis& from_basis,
                                                           const cos::Basis& to_basis) const {
    // Rotate value and derivatives through the common strain storage
    const Base rotated = Base::transformed(from_basis, to_basis);

    // Restore the measure; the derivative coordinates are identical
    HenckyStrain out(rotated.value);
    out.gradient = rotated.gradient;
    out.hessian  = rotated.hessian;
    return out;
}

/**
 * @brief Deviatoric (isochoric) part of the Hencky strain.
 *
 *     dev(H) = H - tr(H) / 3 I
 *
 * With tr(H) = ln(J) the additive split
 *
 *     H = dev(H) + ln(J) / 3 I
 *
 * separates shape change and volume change exactly, not only to first order as
 * for infinitesimal strain. In particular det(exp(dev(H))) = exp(tr(dev(H))) = 1,
 * so the deviator alone describes a volume-preserving deformation.
 *
 * The projection is linear. In Voigt form it is the identity minus 1/3 in every
 * entry of the normal block; engineering shears are unchanged.
 *
 * @return Trace-free logarithmic strain.
 */
template<int N, int Order>
HenckyStrain<N, Order> HenckyStrain<N, Order>::deviator() const {
    // Remove the spherical part tr(H) / 3 from every diagonal entry
    HenckyStrain out(Mat3(this->tensor() - (volumetric() / Precision(3)) * Mat3::Identity()));

    // Apply the same projection to the Voigt rows of the derivatives
    if constexpr (Base::has_jacobian) {
        Mat6 projection = Mat6::Identity();
        projection.template topLeftCorner<3, 3>().array() -= Precision(1) / Precision(3);
        detail::linear_derivatives(out, *this, projection);
    }
    return out;
}

/**
 * @brief Volumetric logarithmic strain.
 *
 * The trace is the sum of the principal logarithmic strains,
 *
 *     tr(H) = ln(lambda_1) + ln(lambda_2) + ln(lambda_3) = ln(lambda_1 lambda_2 lambda_3) = ln(J),
 *
 * i.e. the logarithm of the volume ratio.
 *
 * @return Volumetric logarithmic strain ln(J).
 */
template<int N, int Order>
Precision HenckyStrain<N, Order>::volumetric() const {
    return this->tensor().trace();
}

} // namespace fem::continuum
