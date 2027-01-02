/**
 * @file strain.inl
 * @brief Implements tensor storage, Voigt views and basis changes of strain measures.
 *
 * The symmetric strain tensor is the only stored representation. The
 * engineering-shear Voigt vector is assembled on demand, and component writes
 * keep both symmetric entries consistent. The same linear conversions apply to
 * total strains, increments and variations.
 *
 * @see strain.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#pragma once

#include "../kinematics/quantities/detail/compose.h"

namespace fem::continuum {

// Starts from the undeformed state with zero strain and zero derivatives.
template<int N, int Order>
Strain<N, Order>::Strain()
    : Base(Mat3::Zero()) {}

/**
 * @brief Builds the symmetric tensor from an engineering-shear Voigt vector.
 *
 * Engineering shear strains are the change of the right angle between two
 * initially orthogonal material fibres, gamma_ij = 2 E_ij for i != j. The tensor
 * entries are therefore half the Voigt shear components:
 *
 *          | E_xx          0.5 gamma_xy  0.5 gamma_xz |
 *     E =  | 0.5 gamma_xy  E_yy          0.5 gamma_yz |
 *          | 0.5 gamma_xz  0.5 gamma_yz  E_zz         |
 *
 * @param voigt Strain components ordered as [xx, yy, zz, gamma_yz, gamma_xz, gamma_xy].
 */
template<int N, int Order>
Strain<N, Order>::Strain(const Vec6& voigt)
    : Base(Mat3::Zero()) {
    // Halve the engineering shear strains to obtain tensor components
    const Precision half_yz = Precision(0.5) * voigt(3);
    const Precision half_xz = Precision(0.5) * voigt(4);
    const Precision half_xy = Precision(0.5) * voigt(5);

    // Write both symmetric entries of every shear component
    this->value << voigt(0), half_xy,  half_xz,
                   half_xy,  voigt(1), half_yz,
                   half_xz,  half_yz,  voigt(2);
}

/**
 * @brief Stores the symmetric part of the supplied tensor.
 *
 * Every strain measure of the library is symmetric, sym(E) = 0.5 * (E + E^T).
 * Products such as F^T F are symmetric analytically, so the average only
 * removes round-off asymmetry and leaves exact input unchanged.
 *
 * @param tensor Strain tensor; its symmetric part is stored.
 */
template<int N, int Order>
Strain<N, Order>::Strain(const Mat3& tensor)
    : Base(Mat3(Precision(0.5) * (tensor + tensor.transpose()))) {}

// Reads a named Voigt component.
//
// Normal components are the diagonal entries E_ii. Shear components are
// returned as engineering strains gamma_ij = 2 E_ij, the convention in which
// the Voigt strain vector is work-conjugate to the physical-shear stress
// vector: S : E = sum_i S_ii E_ii + sum_{i<j} S_ij gamma_ij.
template<int N, int Order>
Precision Strain<N, Order>::operator[](Component component) const {
    switch (component) {
        case Component::XX:      return this->value(0, 0);
        case Component::YY:      return this->value(1, 1);
        case Component::ZZ:      return this->value(2, 2);
        case Component::GammaYZ: return Precision(2) * this->value(1, 2);
        case Component::GammaXZ: return Precision(2) * this->value(0, 2);
        case Component::GammaXY: return Precision(2) * this->value(0, 1);
    }
    return Precision(0);
}

/**
 * @brief Writes a named Voigt component.
 *
 * Shear components are supplied as engineering strains gamma_ij and written as
 * E_ij = E_ji = 0.5 gamma_ij, so the tensor stays symmetric under
 * component-wise construction. The prescribed scalar does not depend on the
 * inputs, hence the derivative rows of this component vanish.
 *
 * @param component Named Voigt component to write.
 * @param value Normal strain, or engineering shear strain gamma_ij for shear components.
 */
template<int N, int Order>
void Strain<N, Order>::set(Component component, Precision value) {
    // Derivative row and tensor entry of an engineering shear strain
    const Index     row  = static_cast<Index>(component);
    const Precision half = Precision(0.5) * value;

    // Write the value into the symmetric tensor
    Mat3& tensor = this->value;
    switch (component) {
        case Component::XX:      tensor(0, 0) = value;                     break;
        case Component::YY:      tensor(1, 1) = value;                     break;
        case Component::ZZ:      tensor(2, 2) = value;                     break;
        case Component::GammaYZ: tensor(1, 2) = half; tensor(2, 1) = half; break;
        case Component::GammaXZ: tensor(0, 2) = half; tensor(2, 0) = half; break;
        case Component::GammaXY: tensor(0, 1) = half; tensor(1, 0) = half; break;
        default:                 return;
    }

    // A prescribed component is constant with respect to all inputs
    if constexpr (Base::has_jacobian) this->gradient.row(row).setZero();
    if constexpr (Base::has_hessian ) this->hessian[row].setZero();
}

// Exposes the stored symmetric tensor for tensor algebra in materials.
template<int N, int Order>
const Mat3& Strain<N, Order>::tensor() const {
    return this->value;
}

/**
 * @brief Assembles the engineering-shear Voigt vector.
 *
 *     [E_xx, E_yy, E_zz, 2 E_yz, 2 E_xz, 2 E_xy].
 *
 * The factor two makes the vector work-conjugate to the physical-shear stress
 * vector, so tangents D map strain to stress as S_voigt = D E_voigt.
 *
 * @return Engineering-shear Voigt vector [E_xx, E_yy, E_zz, 2E_yz, 2E_xz, 2E_xy].
 */
template<int N, int Order>
const Vec6 Strain<N, Order>::voigt() const {
    const Mat3& tensor = this->value;

    Vec6 voigt;
    voigt << tensor(0, 0),
             tensor(1, 1),
             tensor(2, 2),
             Precision(2) * tensor(1, 2),
             Precision(2) * tensor(0, 2),
             Precision(2) * tensor(0, 1);
    return voigt;
}

/**
 * @brief Expresses the strain tensor in another orthonormal basis.
 *
 * With Q_from and Q_to holding the basis vectors as columns in global
 * coordinates, the direction cosines between the two bases are
 *
 *     R = Q_to^T Q_from,    R_ij = e_i^to . e_j^from,
 *
 * and a second-order tensor transforms with one R per index:
 *
 *     E'_ij = R_ik R_jl E_kl    <=>    E' = R E R^T.
 *
 * The map is linear in E and independent of the inputs. First and second
 * derivatives therefore transform with the same Voigt operator T.
 *
 * @param from_basis Orthonormal source basis, basis vectors as columns in global coordinates.
 * @param to_basis Orthonormal target basis, basis vectors as columns in global coordinates.
 * @return Strain components in the target basis.
 */
template<int N, int Order>
Strain<N, Order> Strain<N, Order>::transformed(const cos::Basis& from_basis,
                                               const cos::Basis& to_basis) const {
    // Resolve the source basis vectors in the target basis
    const Mat3 R = to_basis.transpose() * from_basis;

    // Rotate both tensor indices
    Strain out(Mat3(R * this->value * R.transpose()));

    // Rotate the derivative rows with the engineering-strain operator
    if constexpr (Base::has_jacobian)
        detail::linear_derivatives(out, *this, get_transformation_matrix(from_basis, to_basis));
    return out;
}

/**
 * @brief Voigt form of the basis change E' = R E R^T for engineering-shear
 * strains.
 *
 * Material tangents are stored in Voigt form, so their rotation needs the 6x6
 * operator T with E'_voigt = T E_voigt. A tangent then rotates as
 * D' = T_stress D T^-1, where T_stress is the physical-shear counterpart of
 * `Stress::get_transformation_matrix()`.
 *
 * @param from_basis Orthonormal source basis, basis vectors as columns in global coordinates.
 * @param to_basis Orthonormal target basis, basis vectors as columns in global coordinates.
 * @return Six-by-six engineering-strain transformation T with E'_voigt = T E_voigt.
 */
template<int N, int Order>
Mat6 Strain<N, Order>::get_transformation_matrix(const cos::Basis& from_basis,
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

    // Rows 0-2: normal components E'_ii = R_ik R_il E_kl. Each off-diagonal pair
    // E_kl + E_lk contributes R_ik R_il once per engineering shear gamma_kl.
    //
    // Rows 3-5: engineering shears gamma'_ij = 2 E'_ij = 2 R_ik R_jl E_kl. The
    // normal columns carry the factor 2 explicitly, the shear columns combine
    // the two symmetric contributions R_ik R_jl + R_il R_jk.
    Mat6 transformation;
    transformation <<
        R11 * R11, R12 * R12, R13 * R13, R12 * R13, R11 * R13, R11 * R12,
        R21 * R21, R22 * R22, R23 * R23, R22 * R23, R21 * R23, R21 * R22,
        R31 * R31, R32 * R32, R33 * R33, R32 * R33, R31 * R33, R31 * R32,
        Precision(2) * R21 * R31, Precision(2) * R22 * R32, Precision(2) * R23 * R33, R22 * R33 + R23 * R32, R21 * R33 + R23 * R31, R21 * R32 + R22 * R31,
        Precision(2) * R11 * R31, Precision(2) * R12 * R32, Precision(2) * R13 * R33, R12 * R33 + R13 * R32, R11 * R33 + R13 * R31, R11 * R32 + R12 * R31,
        Precision(2) * R11 * R21, Precision(2) * R12 * R22, Precision(2) * R13 * R23, R12 * R23 + R13 * R22, R11 * R23 + R13 * R21, R11 * R22 + R12 * R21;
    return transformation;
}

} // namespace fem::continuum
