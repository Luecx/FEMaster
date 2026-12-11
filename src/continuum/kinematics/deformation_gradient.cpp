/**
 * @file deformation_gradient.cpp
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

#include "deformation_gradient.h"

#include "cauchy_green_left.h"
#include "cauchy_green_right.h"
#include "../strain/strain_green_lagrange.h"
#include "../strain/strain_hencky.h"

#include <Eigen/LU>

namespace fem {

/**
 * @brief Stores the supplied gradient as given.
 *
 * Admissibility (det F > 0) is checked by the caller that formed F, because
 * only it knows the element or point.
 *
 * @param tensor Full, generally non-symmetric deformation gradient F.
 */
DeformationGradient::DeformationGradient(const Mat3& tensor)
    : tensor_(tensor) {}

// Exposes the full tensor for linearizations that operate on raw matrices.
const Mat3& DeformationGradient::tensor() const {
    return tensor_;
}

Mat3& DeformationGradient::tensor() {
    return tensor_;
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
Precision DeformationGradient::jacobian() const {
    return tensor_.determinant();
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
Mat3 DeformationGradient::inverse() const {
    return tensor_.inverse();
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
RightCauchyGreen DeformationGradient::right_cauchy_green() const {
    // Contract both factors over the current index: C_IJ = F_kI F_kJ
    return RightCauchyGreen(Mat3(tensor_.transpose() * tensor_));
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
LeftCauchyGreen DeformationGradient::left_cauchy_green() const {
    // Contract both factors over the reference index: b_ij = F_iK F_jK
    return LeftCauchyGreen(Mat3(tensor_ * tensor_.transpose()));
}

// Green-Lagrange strain follows from the material metric, E = 0.5 * (C - I)
GreenLagrangeStrain DeformationGradient::green_lagrange() const { return right_cauchy_green().green_lagrange(); }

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
GreenLagrangeStrain DeformationGradient::green_lagrange_increment(const Mat3& increment) const {
    // First-order change of F^T F in the direction dF
    const Mat3 metric_increment = tensor_.transpose() * increment;

    // Symmetric part of F^T dF, i.e. half the change of the metric C
    return GreenLagrangeStrain(Mat3(Precision(0.5) * (metric_increment + metric_increment.transpose())));
}

// Hencky strain follows from the material metric, H = 0.5 * ln(C) = ln(U)
HenckyStrain DeformationGradient::hencky() const { return right_cauchy_green().hencky(); }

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
DeformationGradient DeformationGradient::elastic_part(const DeformationGradient& Fp) const {
    // Remove the plastic mapping from the right: Fe = F Fp^-1
    return DeformationGradient(Mat3(tensor_ * Fp.inverse()));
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
DeformationGradient DeformationGradient::plastic_part(const DeformationGradient& Fe) const {
    // Remove the elastic mapping from the left: Fp = Fe^-1 F
    return DeformationGradient(Mat3(Fe.inverse() * tensor_));
}

} // namespace fem
