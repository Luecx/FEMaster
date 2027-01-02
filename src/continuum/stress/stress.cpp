/**
 * @file stress.cpp
 * @brief Implements Voigt storage, tensor views and basis changes of stress measures.
 *
 * The physical-shear Voigt vector is the stored representation.
 * Basis changes use the reconstructed symmetric tensor.
 *
 * @see stress.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#include "stress.h"
#include "../tensor_components.h"

namespace fem {

// Starts from the stress-free state.
Stress::Stress()
    : Quantity(Vec6::Zero()) {}

/**
 * @brief Stores a physical-shear Voigt vector.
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
Stress::Stress(const Vec6& voigt)
    : Quantity(voigt) {}

// Stores the symmetric part of the tensor in physical-shear Voigt order.
Stress::Stress(const Mat3& tensor)
    : Quantity(continuum::detail::symmetric_to_voigt(tensor, Precision(1))) {}

Precision Stress::operator[](Component component) const {
    return value(static_cast<Index>(component));
}

void Stress::set(Component component, Precision value) {
    this->value(static_cast<Index>(component)) = value;
}

Mat3 Stress::tensor() const {
    return continuum::detail::voigt_to_symmetric(value, Precision(1));
}

const Vec6 Stress::voigt() const {
    return value;
}

/**
 * @brief Expresses the stress tensor in another orthonormal basis.
 *
 * With the direction cosines R = Q_to^T Q_from every index of a second-order
 * tensor is rotated once:
 *
 *     S'_ij = R_ik R_jl S_kl    <=>    S' = R S R^T.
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
    return Stress(Mat3(R * tensor() * R.transpose()));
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
