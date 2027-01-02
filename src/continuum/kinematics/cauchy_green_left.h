/**
 * @file cauchy_green_left.h
 * @brief Declares the left Cauchy-Green tensor b = F F^T.
 *
 * b is the spatial counterpart of C. It acts on current line elements and is the
 * natural input of spatially formulated hyperelastic models, for example
 * Neo-Hooke written in terms of b and J. It shares eigenvalues, invariants and
 * the volume ratio with C, which are provided by the common `CauchyGreen` base.
 *
 * @see cauchy_green_left.inl
 * @see cauchy_green.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#pragma once

#include "cauchy_green.h"

namespace fem::continuum {

/**
 * @brief Left Cauchy-Green tensor b = F F^T in the current configuration.
 *
 * b measures squared lengths of current line elements in terms of their
 * reference counterparts and is the natural input of spatially formulated
 * hyperelastic models. Storage, J, invariants and the stretch V = sqrt(b) come
 * from `CauchyGreen`; the derived type only fixes the configuration, so b
 * cannot be passed where the material metric C is expected.
 *
 * @tparam N Number of independent inputs of the derivatives.
 * @tparam Order Highest stored derivative: 0 value, 1 gradient, 2 Hessians.
 */
template<int N, int Order>
struct LeftCauchyGreen : CauchyGreen<N, Order> {
    using Base = CauchyGreen<N, Order>;

    // Constructs the identity metric of the undeformed state
    LeftCauchyGreen() = default;

    // Constructs from the symmetric tensor b
    explicit LeftCauchyGreen(const Mat3& tensor);
};

} // namespace fem::continuum

#include "cauchy_green_left.inl"
