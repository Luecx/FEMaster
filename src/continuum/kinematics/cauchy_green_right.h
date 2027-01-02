/**
 * @file cauchy_green_right.h
 * @brief Declares the right Cauchy-Green tensor C = F^T F.
 *
 * C is the metric of the current configuration expressed on reference line
 * elements. It is the natural input of hyperelastic and finite-strain plasticity
 * models formulated in the reference configuration and converts to both material
 * strain measures of the library, Green-Lagrange and Hencky strain.
 *
 * @see cauchy_green_right.inl
 * @see cauchy_green_right.cpp
 * @see cauchy_green.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#pragma once

#include "cauchy_green.h"

namespace fem::continuum {

/**
 * @brief Right Cauchy-Green tensor C = F^T F in the reference configuration.
 *
 * C is the metric of the deformed body expressed on reference line elements,
 * invariant under rigid rotations after the deformation. It is the natural
 * input of material models formulated in the reference configuration and
 * converts to both material strain measures, Green-Lagrange and Hencky strain.
 * Storage, J, invariants and the stretch U = sqrt(C) come from `CauchyGreen`.
 *
 * @tparam N Number of independent inputs of the derivatives.
 * @tparam Order Highest stored derivative: 0 value, 1 gradient, 2 Hessians.
 */
template<int N, int Order>
struct RightCauchyGreen : CauchyGreen<N, Order> {
    using Base = CauchyGreen<N, Order>;

    // Constructs the identity metric of the undeformed state
    RightCauchyGreen() = default;

    // Constructs from the symmetric tensor C
    explicit RightCauchyGreen(const Mat3& tensor);

    // Returns E = 0.5 * (C - I)
    [[nodiscard]] GreenLagrangeStrain<N, Order> green_lagrange() const;

    // Returns H = 0.5 * ln(C). The spectral evaluation exists for the value-only
    // form.
    [[nodiscard]] HenckyStrain<N, Order>        hencky()         const requires(N == 0 && Order == 0);
};

} // namespace fem::continuum

#include "cauchy_green_right.inl"
