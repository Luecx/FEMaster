/**
 * @file shell_generalized_strain.inl
 * @brief Implements storage and component access for generalized shell strains.
 *
 * The implementation maps named membrane, curvature and transverse-shear
 * components onto the section-level eight-entry vector used by shell assembly.
 *
 * @see shell_generalized_strain.h
 */

#pragma once

#include "../kinematics/quantities/detail/compose.h"
#include "../strain/strain_green_lagrange.h"

namespace fem::continuum {

// Starts from the undeformed state with zero strain and zero derivatives.
template<int N, int Order>
ShellGeneralizedStrain<N, Order>::ShellGeneralizedStrain()
    : Base(Vec8::Zero()) {}

// Initialize membrane, curvature and transverse-shear components
template<int N, int Order>
ShellGeneralizedStrain<N, Order>::ShellGeneralizedStrain(const Vec8& values)
    : Base(values) {}

/**
 * @brief Maps natural strain components onto local physical components.
 *
 * The map A is constant with respect to the inputs, so value, gradient and
 * Hessians follow the same linear combination
 *
 *     e_i = A_ij n_j,    de_i = A_ij dn_j,    d2e_i = A_ij d2n_j.
 *
 * @tparam K Number of natural strain components.
 * @tparam Derived Eigen expression of the map.
 * @param natural Natural strain components with their derivatives.
 * @param map Constant 8 x K map to the component order of this type.
 */
template<int N, int Order>
template<int K, class Derived>
ShellGeneralizedStrain<N, Order>::ShellGeneralizedStrain(
    const Quantity<K, N, Order>&      natural,
    const Eigen::MatrixBase<Derived>& map
)
    : Base(Vec8(map * natural.value)) {
    detail::linear_derivatives(*this, natural, map);
}

// Map named components onto the underlying vector
template<int N, int Order>
Precision& ShellGeneralizedStrain<N, Order>::operator[](Component component) requires(Order == 0) {
    return this->value(static_cast<Index>(component));
}

template<int N, int Order>
Precision ShellGeneralizedStrain<N, Order>::operator[](Component component) const {
    return this->value(static_cast<Index>(component));
}

// Extract the three section-kinematic blocks
template<int N, int Order>
Vec3 ShellGeneralizedStrain<N, Order>::membrane() const {
    return this->value.template segment<3>(static_cast<Index>(Component::EpsilonXX));
}

template<int N, int Order>
Vec3 ShellGeneralizedStrain<N, Order>::curvature() const {
    return this->value.template segment<3>(static_cast<Index>(Component::KappaXX));
}

template<int N, int Order>
Vec2 ShellGeneralizedStrain<N, Order>::transverse_shear() const {
    return this->value.template segment<2>(static_cast<Index>(Component::GammaXZ));
}

/**
 * @brief Expresses the generalized shell strain in a rotated in-plane basis.
 *
 * The columns of the rotation hold the target in-plane basis vectors a and b in
 * the current basis. Membrane strain and curvature are symmetric in-plane
 * tensors stored with engineering shear; the transverse shear strains form an
 * in-plane vector.
 *
 * @param rotation In-plane rotation whose columns hold the target basis vectors expressed in the current basis.
 * @return Generalized strain expressed in the target in-plane basis.
 */
template<int N, int Order>
ShellGeneralizedStrain<N, Order> ShellGeneralizedStrain<N, Order>::transformed(const Mat2& rotation) const {
    const Mat8 map = transformation(rotation);

    // Value and derivatives follow the same constant linear map
    ShellGeneralizedStrain out(Vec8(map * this->value));
    detail::linear_derivatives(out, *this, map);
    return out;
}

/**
 * @brief Builds the eight-component generalized shell strain transformation.
 *
 * For a symmetric in-plane tensor eps with target axes a, b and engineering
 * shear gamma_xy = 2 eps_xy the components are
 *
 *     eps'_aa   = a1^2 eps_xx + a2^2 eps_yy + a1 a2 gamma_xy,
 *     eps'_bb   = b1^2 eps_xx + b2^2 eps_yy + b1 b2 gamma_xy,
 *     gamma'_ab = 2 a1 b1 eps_xx + 2 a2 b2 eps_yy + (a1 b2 + a2 b1) gamma_xy.
 *
 * Compared with the stress-resultant block the factor 2 moves from the shear
 * column into the shear row, because the stored shear is engineering strain.
 * The same 3x3 block rotates the curvatures; the transverse shear vector uses
 * R^T.
 *
 * @param rotation In-plane rotation whose columns hold the target basis vectors expressed in the current basis.
 * @return Eight-by-eight component transformation.
 */
template<int N, int Order>
Mat8 ShellGeneralizedStrain<N, Order>::transformation(const Mat2& rotation) {
    const Precision a1  = rotation(0, 0);
    const Precision a2  = rotation(1, 0);
    const Precision b1  = rotation(0, 1);
    const Precision b2  = rotation(1, 1);
    const Precision two = Precision(2);

    // Build the engineering-shear transformation for one symmetric in-plane
    // strain block
    Mat3 plane_strain_transform;
    plane_strain_transform <<
        a1 * a1,       a2 * a2,       a1 * a2,
        b1 * b1,       b2 * b2,       b1 * b2,
        two * a1 * b1, two * a2 * b2, a1 * b2 + a2 * b1;

    const Index membrane_start  = static_cast<Index>(Component::EpsilonXX);
    const Index curvature_start = static_cast<Index>(Component::KappaXX);
    const Index shear_start     = static_cast<Index>(Component::GammaXZ);

    // Apply the same in-plane tensor rotation to membrane strain and curvature,
    // and rotate the transverse shear vector into the target basis
    Mat8 transformation = Mat8::Zero();
    transformation.template block<3, 3>(membrane_start, membrane_start)   = plane_strain_transform;
    transformation.template block<3, 3>(curvature_start, curvature_start) = plane_strain_transform;
    transformation.template block<2, 2>(shear_start, shear_start)         = rotation.transpose();

    return transformation;
}

/**
 * @brief Reconstructs the material-point Green-Lagrange strain at thickness
 * z.
 *
 * First-order shear deformation (Reissner-Mindlin) kinematics keep the shell
 * normal straight but not necessarily perpendicular to the reference surface.
 * The in-plane strain therefore varies linearly through the thickness,
 *
 *     E_ab(z) = eps_ab + z kappa_ab,
 *
 * and the transverse shear strain is constant, 2 E_a3 = gamma_a. E_33 is not
 * part of shell kinematics; it stays zero here and is determined by the
 * plane-stress reduction S_33 = 0 of the material.
 *
 * @param z Thickness coordinate measured from the shell reference surface.
 * @return Material-point Green-Lagrange strain with E_zz = 0, in the same in-plane basis.
 */
template<int N, int Order>
GreenLagrangeStrain<N, Order> ShellGeneralizedStrain<N, Order>::at_thickness(Precision z) const {
    const StaticMatrix<6, 8> map = thickness_map(z);

    // Value and derivatives follow the same constant linear map
    GreenLagrangeStrain<N, Order> out(Vec6(map * this->value));
    detail::linear_derivatives(out, *this, map);
    return out;
}

/**
 * @brief Linear map B(z) from generalized strain to material Voigt strain at
 * z.
 *
 * Rows follow the Voigt order [xx, yy, zz, gamma_yz, gamma_xz, gamma_xy],
 * columns follow `Component`:
 *
 *     E_xx     = eps_xx   + z kappa_xx
 *     E_yy     = eps_yy   + z kappa_yy
 *     gamma_xy = gamma_xy + z kappa_xy
 *     gamma_xz = gamma_xz,    gamma_yz = gamma_yz
 *
 * The zz row stays zero. Because the reconstruction is linear in the
 * generalized strain, B(z) maps increments exactly as well and is the strain
 * factor of the section tangent.
 *
 * @param z Thickness coordinate measured from the shell reference surface.
 * @return Six-by-eight map B(z) = dE_voigt / d(generalized strain).
 */
template<int N, int Order>
StaticMatrix<6, 8> ShellGeneralizedStrain<N, Order>::thickness_map(Precision z) {
    constexpr Index EXX = static_cast<Index>(Component::EpsilonXX);
    constexpr Index EYY = static_cast<Index>(Component::EpsilonYY);
    constexpr Index GXY = static_cast<Index>(Component::GammaXY);
    constexpr Index KXX = static_cast<Index>(Component::KappaXX);
    constexpr Index KYY = static_cast<Index>(Component::KappaYY);
    constexpr Index KXY = static_cast<Index>(Component::KappaXY);
    constexpr Index GXZ = static_cast<Index>(Component::GammaXZ);
    constexpr Index GYZ = static_cast<Index>(Component::GammaYZ);

    StaticMatrix<6, 8> map = StaticMatrix<6, 8>::Zero();

    // In-plane normal strains: membrane strain plus z times curvature
    map(0, EXX) = Precision(1);
    map(0, KXX) = z;
    map(1, EYY) = Precision(1);
    map(1, KYY) = z;

    // Transverse shear is constant through the thickness
    map(3, GYZ) = Precision(1);
    map(4, GXZ) = Precision(1);

    // In-plane engineering shear: membrane shear plus z times twist
    map(5, GXY) = Precision(1);
    map(5, KXY) = z;

    return map;
}

// Expose the complete state for ShellSection evaluation
template<int N, int Order>
const Vec8& ShellGeneralizedStrain<N, Order>::values() const {
    return this->value;
}

template<int N, int Order>
Vec8& ShellGeneralizedStrain<N, Order>::values() requires(Order == 0) {
    return this->value;
}

} // namespace fem::continuum
