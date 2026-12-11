/**
 * @file deformation_gradient.cpp
 * @brief Implements the typed deformation gradient and its derived metrics.
 *
 * All conversions are written out with the continuum-mechanics formula next to
 * the code, so the kinematic chain from F to metrics and strains can be read
 * without consulting the header.
 *
 * @see deformation_gradient.h
 *
 * @author Finn Eggers
 * @date 10.12.2026
 */

#include "deformation_gradient.h"

#include "left_cauchy_green.h"
#include "right_cauchy_green.h"
#include "../strain/volume_strain_green_lagrange.h"
#include "../strain/volume_strain_hencky.h"

#include <Eigen/LU>

namespace fem {

// Store the supplied gradient as given; admissibility is checked by the caller
DeformationGradient::DeformationGradient(const Mat3& tensor)
    : tensor_(tensor) {}

// Expose the full tensor for linearizations that operate on raw matrices
const Mat3& DeformationGradient::tensor() const {
    return tensor_;
}

Mat3& DeformationGradient::tensor() {
    return tensor_;
}

/**
 * @brief Returns the local volume ratio J = det(F).
 *
 * J relates current to reference volume elements, dv = J dV. Physically
 * admissible deformations require J > 0.
 *
 * @return Determinant of the deformation gradient.
 */
Precision DeformationGradient::jacobian() const {
    return tensor_.determinant();
}

/**
 * @brief Returns the inverse deformation gradient F^-1.
 *
 * The inverse is returned as a plain tensor rather than as a deformation
 * gradient, because it maps in the opposite direction (current to reference)
 * and is only ever used as an operator inside push-forward and pull-back
 * formulas.
 *
 * @return Inverse of the stored tensor.
 */
Mat3 DeformationGradient::inverse() const {
    return tensor_.inverse();
}

/**
 * @brief Builds the right Cauchy-Green tensor C = F^T F.
 *
 * C is the metric of the current configuration expressed on reference line
 * elements. It is symmetric and positive definite for admissible F and is
 * independent of rigid rotations applied after the deformation.
 *
 * @return Material metric C in the reference basis.
 */
RightCauchyGreen DeformationGradient::right_cauchy_green() const {
    // Pull the current metric back onto reference line elements
    return RightCauchyGreen(tensor_.transpose() * tensor_);
}

/**
 * @brief Builds the left Cauchy-Green tensor b = F F^T.
 *
 * b is the spatial counterpart of C. It shares its eigenvalues with C, but its
 * eigenvectors are the rotated principal directions in the current configuration.
 *
 * @return Spatial metric b in the current basis.
 */
LeftCauchyGreen DeformationGradient::left_cauchy_green() const {
    // Push the reference metric forward onto current line elements
    return LeftCauchyGreen(tensor_ * tensor_.transpose());
}

// Green-Lagrange strain follows from the material metric, E = 0.5 * (C - I)
VolumeStrainGreenLagrange DeformationGradient::green_lagrange() const { return right_cauchy_green().green_lagrange(); }

// Hencky strain follows from the material metric, H = 0.5 * ln(C) = ln(U)
VolumeStrainHencky DeformationGradient::hencky() const { return right_cauchy_green().hencky(); }

/**
 * @brief Recovers the elastic factor of the multiplicative split.
 *
 *     F = Fe Fp    =>    Fe = F Fp^-1
 *
 * Fe maps the intermediate (stress-free) configuration onto the current
 * configuration. The plastic factor must be invertible.
 *
 * @param Fp Plastic deformation gradient of the split.
 * @return Elastic deformation gradient Fe.
 */
DeformationGradient DeformationGradient::elastic_part(const DeformationGradient& Fp) const {
    // Remove the plastic mapping from the right
    return DeformationGradient(Mat3(tensor_ * Fp.inverse()));
}

/**
 * @brief Recovers the plastic factor of the multiplicative split.
 *
 *     F = Fe Fp    =>    Fp = Fe^-1 F
 *
 * Fp maps the reference configuration onto the intermediate configuration.
 * The elastic factor must be invertible.
 *
 * @param Fe Elastic deformation gradient of the split.
 * @return Plastic deformation gradient Fp.
 */
DeformationGradient DeformationGradient::plastic_part(const DeformationGradient& Fe) const {
    // Remove the elastic mapping from the left
    return DeformationGradient(Mat3(Fe.inverse() * tensor_));
}

} // namespace fem
