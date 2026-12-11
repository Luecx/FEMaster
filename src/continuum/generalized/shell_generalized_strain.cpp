/**
 * @file shell_generalized_strain.cpp
 * @brief Implements storage and component access for generalized shell strains.
 *
 * The implementation maps named membrane, curvature and transverse-shear
 * components onto the section-level eight-entry vector used by shell assembly.
 *
 * @see shell_generalized_strain.h
 */

#include "shell_generalized_strain.h"

#include "../strain/strain_green_lagrange.h"

namespace fem {

// Initialize membrane, curvature and transverse-shear components
ShellGeneralizedStrain::ShellGeneralizedStrain(const Vec8& values)
    : values_(values) {}

// Map named components onto the underlying vector
Precision& ShellGeneralizedStrain::operator[](Component component) {
    return values_(static_cast<Index>(component));
}

Precision ShellGeneralizedStrain::operator[](Component component) const {
    return values_(static_cast<Index>(component));
}

// Extract the three section-kinematic blocks
Vec3 ShellGeneralizedStrain::membrane() const {
    return values_.template segment<3>(static_cast<Index>(Component::EpsilonXX));
}

Vec3 ShellGeneralizedStrain::curvature() const {
    return values_.template segment<3>(static_cast<Index>(Component::KappaXX));
}

Vec2 ShellGeneralizedStrain::transverse_shear() const {
    return values_.template segment<2>(static_cast<Index>(Component::GammaXZ));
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
ShellGeneralizedStrain ShellGeneralizedStrain::transformed(const Mat2& rotation) const {
    return ShellGeneralizedStrain(transformation(rotation) * values_);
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
Mat8 ShellGeneralizedStrain::transformation(const Mat2& rotation) {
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
GreenLagrangeStrain ShellGeneralizedStrain::at_thickness(Precision z) const {
    return GreenLagrangeStrain(Vec6(thickness_map(z) * values_));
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
StaticMatrix<6, 8> ShellGeneralizedStrain::thickness_map(Precision z) {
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
const Vec8& ShellGeneralizedStrain::values() const {
    return values_;
}

Vec8& ShellGeneralizedStrain::values() {
    return values_;
}

} // namespace fem
