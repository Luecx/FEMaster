/**
 * @file stress.cpp
 * @brief Implements Voigt storage, tensor views and basis changes of stress measures.
 *
 * The physical-shear Voigt vector is the only stored representation. The
 * symmetric tensor is reconstructed on demand, and basis changes rotate that
 * tensor directly.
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
 * face), so they are stored unscaled and describe both symmetric entries:
 *
 *          | S_xx  S_xy  S_xz |
 *     S =  | S_xy  S_yy  S_yz |
 *          | S_xz  S_yz  S_zz |
 *
 * @param voigt Stress components ordered as [xx, yy, zz, yz, xz, xy].
 */
Stress::Stress(const Vec6& voigt)
    : Quantity(voigt) {}

/**
 * @brief Stores the symmetric part of the supplied tensor.
 *
 * Only six components are stored, so the tensor is reduced to
 * sym(S) = 0.5 * (S + S^T). Push-forward and pull-back products are symmetric
 * analytically; the average only removes round-off asymmetry. The generally
 * non-symmetric Mandel stress has its own nine-component storage.
 *
 * @param tensor Stress tensor; its symmetric part is stored.
 */
Stress::Stress(const Mat3& tensor)
    : Quantity(continuum::detail::symmetric_to_voigt(tensor, Precision(1))) {}

/**
 * @brief Reads a named Voigt component.
 *
 * Shear components are physical stresses S_ij without a factor two, in contrast
 * to the engineering shears of `Strain`.
 *
 * @param component Named Voigt component to read.
 * @return Physical stress component.
 */
Precision Stress::operator[](Component component) const {
    return value(static_cast<Index>(component));
}

/**
 * @brief Writes a named Voigt component.
 *
 * By the balance of angular momentum the Cauchy stress is symmetric,
 * sigma_ij = sigma_ji, and so are PK2 and Kirchhoff stress. One stored shear
 * component therefore describes both tensor entries.
 *
 * @param component Named Voigt component to write.
 * @param value Physical stress component.
 */
void Stress::set(Component component, Precision value) {
    this->value(static_cast<Index>(component)) = value;
}

/**
 * @brief Reconstructs the symmetric tensor for tensor algebra in materials and
 * elements.
 *
 * Physical shear stresses enter both symmetric entries unscaled. The result is
 * a copy; writing to it does not change the stored stress.
 *
 * @return Symmetric stress tensor.
 */
Mat3 Stress::tensor() const {
    return continuum::detail::voigt_to_symmetric(value, Precision(1));
}

/**
 * @brief Returns the physical-shear Voigt vector.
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
