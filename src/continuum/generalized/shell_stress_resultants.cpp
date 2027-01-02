/**
 * @file shell_stress_resultants.cpp
 * @brief Implements storage and block access for generalized shell resultants.
 *
 * The implementation exposes membrane, moment and transverse-shear blocks from
 * the eight-entry state assembled by shell sections.
 *
 * @see shell_stress_resultants.h
 */

#include "shell_stress_resultants.h"

#include "../stress/stress_pk2.h"

namespace fem {

// Starts from zero resultants.
ShellStressResultants::ShellStressResultants()
    : Quantity(Vec8::Zero()) {}

// Initialize all generalized shell forces and moments
ShellStressResultants::ShellStressResultants(const Vec8& values)
    : Quantity(values) {}

// Map named components onto the underlying vector
Precision& ShellStressResultants::operator[](Component component) {
    return value(static_cast<Index>(component));
}

Precision ShellStressResultants::operator[](Component component) const {
    return value(static_cast<Index>(component));
}

// Extract the three physical resultant blocks
Vec3 ShellStressResultants::membrane() const {
    return value.template segment<3>(static_cast<Index>(Component::NXX));
}

Vec3 ShellStressResultants::moments() const {
    return value.template segment<3>(static_cast<Index>(Component::MXX));
}

Vec2 ShellStressResultants::transverse_shear() const {
    return value.template segment<2>(static_cast<Index>(Component::QX));
}

/**
 * @brief Expresses the shell stress resultants in a rotated in-plane basis.
 *
 * The columns of the rotation hold the target in-plane basis vectors a and b in
 * the current basis. N and M are symmetric in-plane tensors and transform as
 * N' = R^T N R; Q is an in-plane vector and transforms as Q' = R^T Q.
 *
 * @param rotation In-plane rotation whose columns hold the target basis vectors expressed in the current basis.
 * @return Resultants expressed in the target in-plane basis.
 */
ShellStressResultants ShellStressResultants::transformed(const Mat2& rotation) const {
    return ShellStressResultants(transformation(rotation) * value);
}

/**
 * @brief Builds the eight-component shell stress-resultant transformation.
 *
 * For a symmetric in-plane tensor with target axes a, b the components are
 *
 *     N'_aa = a . N a = a1^2 N_xx + a2^2 N_yy + 2 a1 a2 N_xy,
 *     N'_bb = b . N b = b1^2 N_xx + b2^2 N_yy + 2 b1 b2 N_xy,
 *     N'_ab = a . N b = a1 b1 N_xx + a2 b2 N_yy + (a1 b2 + a2 b1) N_xy.
 *
 * The same 3x3 block rotates the moments; the transverse shear forces use the
 * vector rotation R^T.
 *
 * @param rotation In-plane rotation whose columns hold the target basis vectors expressed in the current basis.
 * @return Eight-by-eight component transformation.
 */
Mat8 ShellStressResultants::transformation(const Mat2& rotation) {
    const Precision a1 = rotation(0, 0);
    const Precision a2 = rotation(1, 0);
    const Precision b1 = rotation(0, 1);
    const Precision b2 = rotation(1, 1);
    const Precision two = Precision(2);

    // Build the physical-shear transformation for one symmetric in-plane
    // stress-resultant block
    Mat3 plane_stress_transform;
    plane_stress_transform <<
        a1 * a1, a2 * a2, two * a1 * a2,
        b1 * b1, b2 * b2, two * b1 * b2,
        a1 * b1, a2 * b2, a1 * b2 + a2 * b1;

    const Index membrane_start = static_cast<Index>(Component::NXX);
    const Index moment_start   = static_cast<Index>(Component::MXX);
    const Index shear_start    = static_cast<Index>(Component::QX);

    // Apply the same in-plane tensor rotation to membrane forces and moments,
    // and rotate the transverse shear force vector into the target basis
    Mat8 transformation = Mat8::Zero();
    transformation.template block<3, 3>(membrane_start, membrane_start) = plane_stress_transform;
    transformation.template block<3, 3>(moment_start, moment_start)     = plane_stress_transform;
    transformation.template block<2, 2>(shear_start, shear_start)       = rotation.transpose();

    return transformation;
}

/**
 * @brief Adds the contribution of one material point to the resultants.
 *
 * The resultants are thickness integrals of the material stress,
 *
 *     N_ab = int S_ab dz,    M_ab = int S_ab z dz,    Q_a = k int S_a3 dz,
 *
 * with in-plane indices a, b and the transverse shear correction k (5/6 for a
 * homogeneous plate, which corrects the constant shear strain of first-order
 * shear deformation theory against the parabolic exact distribution). A
 * quadrature with points z_q and weights w_q turns each integral into a sum,
 * and this function adds the term of one point. S_33 = 0 under plane stress
 * and does not enter.
 *
 * @param stress Material-point PK2 stress in the section basis.
 * @param z Thickness coordinate measured from the shell reference surface.
 * @param weight Thickness integration weight of the material point.
 * @param shear_correction Transverse shear correction factor k of the section.
 */
void ShellStressResultants::accumulate(const PK2Stress& stress,
                                       Precision        z,
                                       Precision        weight,
                                       Precision        shear_correction) {
    // R += w A(z) S_voigt with the resultant map A(z) of this thickness point
    value.noalias() += weight * thickness_map(z, shear_correction) * stress.voigt();
}

/**
 * @brief Linear map A(z) from material Voigt stress to the resultant
 * integrand at z.
 *
 * Columns follow the Voigt order [xx, yy, zz, yz, xz, xy], rows follow
 * `Component`:
 *
 *     [N_xx, N_yy, N_xy] <- [S_xx, S_yy, S_xy]
 *     [M_xx, M_yy, M_xy] <- z [S_xx, S_yy, S_xy]
 *     [Q_x,  Q_y]        <- k [S_xz, S_yz]
 *
 * The zz column stays zero. A(z) is the transpose of the strain map B(z) of
 * `ShellGeneralizedStrain::thickness_map()` up to the shear correction, which
 * makes the integrated section tangent dR/dE_gen = sum_q w_q A(z_q) D B(z_q)
 * symmetric for symmetric material tangents D.
 *
 * @param z Thickness coordinate measured from the shell reference surface.
 * @param shear_correction Transverse shear correction factor k of the section.
 * @return Eight-by-six map A(z) = dR / dS_voigt for a unit weight.
 */
StaticMatrix<8, 6> ShellStressResultants::thickness_map(Precision z,
                                                        Precision shear_correction) {
    constexpr Index NXX = static_cast<Index>(Component::NXX);
    constexpr Index NYY = static_cast<Index>(Component::NYY);
    constexpr Index NXY = static_cast<Index>(Component::NXY);
    constexpr Index MXX = static_cast<Index>(Component::MXX);
    constexpr Index MYY = static_cast<Index>(Component::MYY);
    constexpr Index MXY = static_cast<Index>(Component::MXY);
    constexpr Index QX  = static_cast<Index>(Component::QX);
    constexpr Index QY  = static_cast<Index>(Component::QY);

    StaticMatrix<8, 6> map = StaticMatrix<8, 6>::Zero();

    // Membrane forces integrate the in-plane stresses
    map(NXX, 0) = Precision(1);
    map(NYY, 1) = Precision(1);
    map(NXY, 5) = Precision(1);

    // Bending moments carry the lever arm z about the reference surface
    map(MXX, 0) = z;
    map(MYY, 1) = z;
    map(MXY, 5) = z;

    // Reissner-Mindlin shear forces with the section's shear correction
    map(QX, 4) = shear_correction;
    map(QY, 3) = shear_correction;

    return map;
}

// Expose the complete state for shell element assembly
const Vec8& ShellStressResultants::values() const {
    return value;
}

Vec8& ShellStressResultants::values() {
    return value;
}

} // namespace fem
