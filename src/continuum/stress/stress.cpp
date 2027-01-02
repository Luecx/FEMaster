/**
 * @file stress.cpp
 * @brief Implements tensor storage, Voigt views and basis changes of stress measures.
 *
 * The tensor is the only stored representation. The physical-shear Voigt
 * vector is assembled on demand from the upper triangle, and basis changes
 * rotate the tensor directly, which keeps them valid for non-symmetric
 * measures as well.
 *
 * @see stress.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#include "stress.h"

namespace fem {

// Starts from the stress-free state.
Stress::Stress()
    : Quantity(Mat3::Zero()) {}

/**
 * @brief Builds the symmetric tensor from a physical-shear Voigt vector.
 *
 * Shear stresses are tensor components themselves (traction per area on a
 * face), so they enter both symmetric entries unscaled:
 *
 *          | S_xx  S_xy  S_xz |
 *     S =  | S_xy  S_yy  S_yz |
 *          | S_xz  S_yz  S_zz |
 *
 * @param voigt Stress components ordered as [xx, yy, zz, yz, xz, xy].
 */
Stress::Stress(const Vec6& voigt) {
    value << voigt(0), voigt(5), voigt(4),
             voigt(5), voigt(1), voigt(3),
             voigt(4), voigt(3), voigt(2);
}

/**
 * @brief Stores the supplied tensor unchanged.
 *
 * Symmetric measures symmetrize in their own constructors; the Mandel stress
 * relies on this constructor keeping a non-symmetric tensor intact.
 *
 * @param tensor Full stress tensor, stored as supplied.
 */
Stress::Stress(const Mat3& tensor)
    : Quantity(tensor) {}

// Reads a named Voigt component.
//
// Shear components are read from the upper triangle. For the symmetric
// measures both triangles agree; the non-symmetric Mandel stress deletes this
// accessor because a single shear value would be ambiguous there.
Precision Stress::operator[](Component component) const {
    switch (component) {
        case Component::XX: return value(0, 0);
        case Component::YY: return value(1, 1);
        case Component::ZZ: return value(2, 2);
        case Component::YZ: return value(1, 2);
        case Component::XZ: return value(0, 2);
        case Component::XY: return value(0, 1);
    }
    return Precision(0);
}

/**
 * @brief Writes a named Voigt component.
 *
 * By the balance of angular momentum the Cauchy stress is symmetric,
 * sigma_ij = sigma_ji, and so are PK2 and Kirchhoff stress. Shear components
 * are therefore written into both entries to keep the tensor symmetric.
 *
 * @param component Named Voigt component to write.
 * @param value Physical stress component.
 */
void Stress::set(Component component, Precision value) {
    Mat3& tensor = this->value;
    switch (component) {
        case Component::XX: tensor(0, 0) = value;                       break;
        case Component::YY: tensor(1, 1) = value;                       break;
        case Component::ZZ: tensor(2, 2) = value;                       break;
        case Component::YZ: tensor(1, 2) = value; tensor(2, 1) = value; break;
        case Component::XZ: tensor(0, 2) = value; tensor(2, 0) = value; break;
        case Component::XY: tensor(0, 1) = value; tensor(1, 0) = value; break;
    }
}

// Exposes the stored tensor for tensor algebra in materials and elements.
const Mat3& Stress::tensor() const {
    return value;
}

/**
 * @brief Assembles the physical-shear Voigt vector.
 *
 *     [S_xx, S_yy, S_zz, S_yz, S_xz, S_xy].
 *
 * Paired with the engineering-shear strain vector the stress power is the plain
 * dot product, S : dE = S_voigt . dE_voigt, which is why element and section
 * code can assemble residuals and tangents in Voigt form.
 *
 * @return Physical-shear Voigt vector [S_xx, S_yy, S_zz, S_yz, S_xz, S_xy].
 */
const Vec6 Stress::voigt() const {
    Vec6 voigt;
    voigt << value(0, 0),
             value(1, 1),
             value(2, 2),
             value(1, 2),
             value(0, 2),
             value(0, 1);
    return voigt;
}

/**
 * @brief Expresses the stress tensor in another orthonormal basis.
 *
 * With the direction cosines R = Q_to^T Q_from every index of a second-order
 * tensor is rotated once:
 *
 *     S'_ij = R_ik R_jl S_kl    <=>    S' = R S R^T.
 *
 * The formula applies to symmetric and non-symmetric tensors alike, so the
 * Mandel stress can reuse it.
 *
 * @param from_basis Orthonormal source basis, basis vectors as columns in global coordinates.
 * @param to_basis Orthonormal target basis, basis vectors as columns in global coordinates.
 * @return Stress components in the target basis.
 */
Stress Stress::transformed(const cos::Basis& from_basis,
                           const cos::Basis& to_basis) const {
    // Resolve the source basis vectors in the target basis
    const Mat3 R = to_basis.transpose() * from_basis;

    // Rotate both tensor indices
    return Stress(Mat3(R * value * R.transpose()));
}

/**
 * @brief Voigt form of the basis change S' = R S R^T for physical-shear
 * stresses.
 *
 * Material tangents are stored in Voigt form, so their rotation needs the 6x6
 * operator T with S'_voigt = T S_voigt. Together with the engineering-strain
 * operator of `Strain` a tangent rotates as D' = T D T_strain^-1. For a pure
 * rotation T_strain^-1 = T^T, so D' = T D T^T.
 *
 * @param from_basis Orthonormal source basis, basis vectors as columns in global coordinates.
 * @param to_basis Orthonormal target basis, basis vectors as columns in global coordinates.
 * @return Six-by-six physical-shear transformation T with S'_voigt = T S_voigt.
 */
Mat6 Stress::get_transformation_matrix(const cos::Basis& from_basis,
                                       const cos::Basis& to_basis) {
    // Direction cosines R_ij = e_i^to . e_j^from
    const Mat3 R = to_basis.transpose() * from_basis;

    const Precision R11 = R(0, 0);
    const Precision R12 = R(0, 1);
    const Precision R13 = R(0, 2);
    const Precision R21 = R(1, 0);
    const Precision R22 = R(1, 1);
    const Precision R23 = R(1, 2);
    const Precision R31 = R(2, 0);
    const Precision R32 = R(2, 1);
    const Precision R33 = R(2, 2);

    // Rows 0-2: normal components S'_ii = R_ik R_il S_kl. Each physical shear
    // S_kl = S_lk appears twice in the double sum, hence the factor 2 in the
    // shear columns.
    //
    // Rows 3-5: shear components S'_ij = R_ik R_jl S_kl. Normal columns enter
    // once, shear columns combine the symmetric contributions
    // R_ik R_jl + R_il R_jk.
    Mat6 transformation;
    transformation <<
        R11 * R11, R12 * R12, R13 * R13, Precision(2) * R12 * R13, Precision(2) * R11 * R13, Precision(2) * R11 * R12,
        R21 * R21, R22 * R22, R23 * R23, Precision(2) * R22 * R23, Precision(2) * R21 * R23, Precision(2) * R21 * R22,
        R31 * R31, R32 * R32, R33 * R33, Precision(2) * R32 * R33, Precision(2) * R31 * R33, Precision(2) * R31 * R32,
        R21 * R31, R22 * R32, R23 * R33, R22 * R33 + R23 * R32, R21 * R33 + R23 * R31, R21 * R32 + R22 * R31,
        R11 * R31, R12 * R32, R13 * R33, R12 * R33 + R13 * R32, R11 * R33 + R13 * R31, R11 * R32 + R12 * R31,
        R11 * R21, R12 * R22, R13 * R23, R12 * R23 + R13 * R22, R11 * R23 + R13 * R21, R11 * R22 + R12 * R21;
    return transformation;
}

} // namespace fem
