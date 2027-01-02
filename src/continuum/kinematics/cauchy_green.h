/**
 * @file cauchy_green.h
 * @brief Declares the common base of the right and left Cauchy-Green tensors.
 *
 * Both Cauchy-Green tensors are symmetric positive-definite metrics derived from
 * the deformation gradient:
 *
 *     C = F^T F    (right, material, acts on reference line elements)
 *     b = F F^T    (left,  spatial,  acts on current line elements)
 *
 * They share their eigenvalues, their principal invariants and the volume ratio
 * J = sqrt(det). This base provides exactly these shared quantities; the derived
 * types `RightCauchyGreen` and `LeftCauchyGreen` carry the configuration.
 *
 * Values and derivative rows use engineering Voigt coordinates
 * [C_xx, C_yy, C_zz, 2C_yz, 2C_xz, 2C_xy], the same order as strain.
 * The symmetric tensor is reconstructed on demand for tensor algebra such as
 * inverses, eigen decompositions and products.
 *
 * @see cauchy_green.inl
 * @see cauchy_green.cpp
 * @see cauchy_green_right.h
 * @see cauchy_green_left.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#pragma once

#include "../quantity.h"
#include "../quantity_fwd.h"

namespace fem::continuum {

/**
 * @brief Common storage and invariants of the Cauchy-Green deformation tensors.
 *
 * Default construction gives the identity metric of the undeformed state.
 * Symmetry is a caller precondition; only six components are stored, so the
 * reconstructed tensor is always symmetric.
 *
 * @tparam N Number of independent inputs of the derivatives.
 * @tparam Order Highest stored derivative: 0 value, 1 gradient, 2 Hessians.
 */
template<int N, int Order>
struct CauchyGreen : Quantity<6, N, Order> {
    using Base = Quantity<6, N, Order>;

    // Constructs the identity metric of the undeformed state
    CauchyGreen();

    // Constructs from a symmetric positive-definite metric tensor
    explicit CauchyGreen(const Mat3& tensor);

    // Reconstructs the symmetric metric
    [[nodiscard]] Mat3 tensor() const;

    // Checks whether the symmetric metric is finite and positive definite.
    [[nodiscard]] bool is_positive_definite() const;

    // Returns the volume ratio J = sqrt(det)
    [[nodiscard]] Precision jacobian() const;

    // Returns the inverse metric
    [[nodiscard]] Mat3 inverse() const;

    // Returns the principal invariants [I1, I2, I3]
    [[nodiscard]] Vec3 invariants() const;

    // Returns the positive-definite square root: U = sqrt(C) or V = sqrt(b).
    // The spectral evaluation exists for the value-only form.
    [[nodiscard]] DeformationGradient<N, Order> stretch() const requires(N == 0 && Order == 0);
};

} // namespace fem::continuum

#include "cauchy_green.inl"
