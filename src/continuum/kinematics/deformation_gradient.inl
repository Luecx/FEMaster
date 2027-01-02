/**
 * @file deformation_gradient.inl
 * @brief Implements the typed deformation gradient and its derived quantities.
 *
 * Every conversion is written out with its continuum-mechanics formula, so the
 * kinematic chain from F to metrics, strains and multiplicative factors can be
 * read without consulting the header.
 *
 * @see deformation_gradient.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#pragma once

#include "cauchy_green_left.h"
#include "cauchy_green_right.h"
#include "quantities/detail/compose.h"
#include "../strain/strain_green_lagrange.h"
#include "../strain/strain_hencky.h"

#include <Eigen/LU>

namespace fem::continuum {

// Starts from the identity of the undeformed state.
template<int N, int Order>
DeformationGradient<N, Order>::DeformationGradient()
    : DeformationGradient(Mat3::Identity()) {}

/**
 * @brief Stores the supplied gradient as given.
 *
 * Admissibility (det F > 0) is checked by the caller that formed F, because
 * only it knows the element or point.
 *
 * @param tensor Full, generally non-symmetric deformation gradient F.
 */
template<int N, int Order>
DeformationGradient<N, Order>::DeformationGradient(const Mat3& tensor)
    : Base(Eigen::Map<const StaticVector<9>>(tensor.data())) {}

/**
 * @brief Interpolates the deformation gradient from nodal translations.
 *
 * With x = X + sum_a N_a(X) u_a follows
 *
 *     F_ij = delta_ij + sum_a u_ai dN_a/dX_j,
 *
 * which is affine in the nodal translations. The only non-zero derivatives are
 *
 *     dF_ij / du_ai = dN_a/dX_j,
 *
 * i.e. a multiple of the 3x3 identity per node a and column j of vec(F). All
 * second derivatives vanish.
 *
 * @tparam Nodes Number of nodes, three translations each.
 * @param displacements Nodal translations [u_1, u_2, ...].
 * @param dNdX Shape-function derivatives in the reference basis, one row per node.
 */
template<int N, int Order>
template<int Nodes>
DeformationGradient<N, Order>::DeformationGradient(
    const StaticVector<3 * Nodes>& displacements,
    const StaticMatrix<Nodes, 3>&  dNdX
) requires(N == 3 * Nodes)
    : DeformationGradient() {
    for (Index a = 0; a < Nodes; ++a) {
        // Add the displacement gradient u_a (dN_a/dX)^T of this node
        Eigen::Map<Mat3>(this->value.data()).noalias() += displacements.template segment<3>(3 * a) * dNdX.row(a);

        // Column j of F occupies the rows 3j .. 3j + 2 of vec(F)
        if constexpr (Base::has_jacobian) {
            for (Index j = 0; j < 3; ++j)
                this->gradient.template block<3, 3>(3 * j, 3 * a).diagonal().setConstant(dNdX(a, j));
        }
    }
}

/**
 * @brief Reconstructs the full tensor for linearizations that operate on raw
 * matrices.
 *
 * The nine components are stored column by column, F_ij = value(3j + i). The
 * result is a copy; writing to it does not change the stored gradient.
 *
 * @return Full, generally non-symmetric tensor F.
 */
template<int N, int Order>
Mat3 DeformationGradient<N, Order>::tensor() const {
    return Eigen::Map<const Mat3>(this->value.data());
}

/**
 * @brief Local volume ratio J = det(F).
 *
 * A reference volume element dV maps onto the current volume element
 *
 *     dv = J dV,
 *
 * so J > 0 is required for every physically admissible deformation, J = 1
 * marks an isochoric deformation and J < 1 a compression.
 *
 * @return Volume ratio J = det(F).
 */
template<int N, int Order>
Precision DeformationGradient<N, Order>::jacobian() const {
    return tensor().determinant();
}

/**
 * @brief Inverse deformation gradient F^-1.
 *
 * F maps reference onto current line elements, dx = F dX, so the inverse maps
 * them back, dX = F^-1 dx. It is returned as a plain tensor instead of a
 * deformation gradient because it is only used as an operator inside
 * push-forward and pull-back formulas, never as a deformation state.
 *
 * @return Inverse deformation gradient F^-1.
 */
template<int N, int Order>
Mat3 DeformationGradient<N, Order>::inverse() const {
    return tensor().inverse();
}

/**
 * @brief Right Cauchy-Green tensor C = F^T F.
 *
 * The squared current length of a reference line element follows as
 *
 *     |dx|^2 = dx . dx = dX . (F^T F) dX = dX . C dX,
 *
 * so C is the metric of the current configuration expressed on reference line
 * elements. With the polar decomposition F = R U the rotation cancels,
 * C = U^T R^T R U = U^2, so C is unaffected by rigid rotations applied after the
 * deformation. C is symmetric and positive definite for admissible F.
 *
 * @return Material metric C in the reference basis.
 */
template<int N, int Order>
RightCauchyGreen<N, Order> DeformationGradient<N, Order>::right_cauchy_green() const {
    // Contract both factors over the current index: C_IJ = F_kI F_kJ
    const Mat3 F = tensor();
    RightCauchyGreen<N, Order> out(Mat3(F.transpose() * F));

    // Chain dC = dF^T F + F^T dF with the derivatives of F
    differentiate_metric<true>(out, Precision(1));
    return out;
}

/**
 * @brief Left Cauchy-Green tensor b = F F^T.
 *
 * b is the spatial counterpart of C. With F = V R it equals b = V^2, so it
 * carries the same principal stretches as C, but its eigenvectors are the
 * principal directions rotated into the current configuration.
 *
 * @return Spatial metric b in the current basis.
 */
template<int N, int Order>
LeftCauchyGreen<N, Order> DeformationGradient<N, Order>::left_cauchy_green() const {
    // Contract both factors over the reference index: b_ij = F_iK F_jK
    const Mat3 F = tensor();
    LeftCauchyGreen<N, Order> out(Mat3(F * F.transpose()));

    // Chain db = dF F^T + F dF^T with the derivatives of F
    differentiate_metric<false>(out, Precision(1));
    return out;
}

/**
 * @brief Green-Lagrange strain E = 0.5 * (F^T F - I).
 *
 * The derivatives are evaluated directly from F. With Order = 1 the gradient is
 * the strain-displacement matrix B, with Order = 2 each Hessian is the second
 * derivative of one Voigt component, as used by the geometric stiffness.
 *
 * @return Green-Lagrange strain in the reference basis.
 */
template<int N, int Order>
GreenLagrangeStrain<N, Order> DeformationGradient<N, Order>::green_lagrange() const {
    // Halve the change of the material metric, E = 0.5 * (C - I)
    const Mat3 F = tensor();
    GreenLagrangeStrain<N, Order> out(Mat3(Precision(0.5) * (F.transpose() * F - Mat3::Identity())));

    // Chain dE = 0.5 * (dF^T F + F^T dF) with the derivatives of F
    differentiate_metric<true>(out, Precision(0.5));
    return out;
}

/**
 * @brief Directional derivative of the Green-Lagrange strain.
 *
 * Perturbing F by an increment dF in E(F) = 0.5 * (F^T F - I) gives
 *
 *     E(F + h dF) = 0.5 * (F^T F + h (F^T dF + dF^T F) + h^2 dF^T dF - I),
 *
 * so the first-order term is
 *
 *     dE = d/dh E(F + h dF) |_(h=0) = 0.5 * (F^T dF + dF^T F) = sym(F^T dF).
 *
 * dE is exactly the strain variation that is work-conjugate to S in the
 * virtual work S : dE, and the strain increment used by linearized stress
 * recovery dS = D dE. It is linear in dF and symmetric by construction.
 *
 * @param increment Increment or variation dF of the deformation gradient.
 * @return Green-Lagrange strain increment dE in the reference basis.
 */
template<int N, int Order>
GreenLagrangeStrain<N, Order> DeformationGradient<N, Order>::green_lagrange_increment(const Mat3& increment) const requires(Order == 0) {
    // First-order change of F^T F in the direction dF
    const Mat3 metric_increment = tensor().transpose() * increment;

    // Symmetric part of F^T dF, i.e. half the change of the metric C
    return GreenLagrangeStrain<N, Order>(Mat3(Precision(0.5) * (metric_increment + metric_increment.transpose())));
}

// Hencky strain follows from the material metric, H = 0.5 * ln(C) = ln(U)
template<int N, int Order>
HenckyStrain<N, Order> DeformationGradient<N, Order>::hencky() const requires(N == 0 && Order == 0) {
    return right_cauchy_green().hencky();
}

/**
 * @brief Elastic factor of the multiplicative split F = Fe Fp.
 *
 * Fp maps the reference configuration onto the stress-free intermediate
 * configuration, Fe maps the intermediate onto the current configuration.
 * Multiplying the split with Fp^-1 from the right isolates the elastic part,
 *
 *     F Fp^-1 = Fe Fp Fp^-1 = Fe.
 *
 * The plastic factor must be invertible.
 *
 * @param Fp Plastic deformation gradient Fp of the split; must be invertible.
 * @return Elastic deformation gradient Fe.
 */
template<int N, int Order>
DeformationGradient<N, Order> DeformationGradient<N, Order>::elastic_part(const DeformationGradient<>& Fp) const requires(Order == 0) {
    // Remove the plastic mapping from the right: Fe = F Fp^-1
    return DeformationGradient(Mat3(tensor() * Fp.inverse()));
}

/**
 * @brief Plastic factor of the multiplicative split F = Fe Fp.
 *
 * Multiplying the split with Fe^-1 from the left isolates the plastic part,
 *
 *     Fe^-1 F = Fe^-1 Fe Fp = Fp.
 *
 * The elastic factor must be invertible.
 *
 * @param Fe Elastic deformation gradient Fe of the split; must be invertible.
 * @return Plastic deformation gradient Fp.
 */
template<int N, int Order>
DeformationGradient<N, Order> DeformationGradient<N, Order>::plastic_part(const DeformationGradient<>& Fe) const requires(Order == 0) {
    // Remove the elastic mapping from the left: Fp = Fe^-1 F
    return DeformationGradient(Mat3(Fe.inverse() * tensor()));
}

/**
 * @brief Differentiates a metric of F and chains it with the derivatives of F.
 *
 * For unit directions A and B of the nine components of F the metric
 * M = F^T F has the directional derivatives
 *
 *     dM[A]     = A^T F + F^T A,
 *     d2M[A, B] = A^T B + B^T A,
 *
 * and M = F F^T correspondingly
 *
 *     dM[A]     = A F^T + F A^T,
 *     d2M[A, B] = A B^T + B A^T.
 *
 * Both are written in engineering Voigt rows. The chain rule with F(q) yields
 * the derivatives with respect to the N inputs.
 *
 * @tparam Right True for F^T F, false for F F^T.
 * @tparam Result Symmetric measure whose value has already been set.
 * @param out Measure that receives the derivatives.
 * @param scale Constant factor of the metric, 0.5 for Green-Lagrange strain.
 */
template<int N, int Order>
template<bool Right, class Result>
void DeformationGradient<N, Order>::differentiate_metric(Result& out, Precision scale) const {
    if constexpr (Base::has_jacobian) {
        const Mat3 F = tensor();

        // Derivatives of the metric with respect to vec(F)
        Quantity<6, 9, Order> local(out.value);

        for (Index a = 0; a < 9; ++a) {
            // Unit direction of component a, column-major
            Mat3 A = Mat3::Zero();
            A.data()[a] = Precision(1);

            // First derivative in direction A
            Mat3 first;
            if constexpr (Right) first = A.transpose() * F + F.transpose() * A;
            else                 first = A * F.transpose() + F * A.transpose();
            local.gradient.col(a) = scale * Strain<>(first).voigt();

            // Second derivative in directions A and B, independent of F
            if constexpr (Base::has_hessian) {
                for (Index b = 0; b < 9; ++b) {
                    Mat3 B = Mat3::Zero();
                    B.data()[b] = Precision(1);

                    Mat3 second;
                    if constexpr (Right) second = A.transpose() * B + B.transpose() * A;
                    else                 second = A * B.transpose() + B * A.transpose();

                    const Vec6 components = scale * Strain<>(second).voigt();
                    for (Index i = 0; i < 6; ++i) local.hessian[i](a, b) = components(i);
                }
            }
        }

        // Chain with dF/dq and d2F/dq2
        detail::compose(local, *this, out);
    }
}

} // namespace fem::continuum
