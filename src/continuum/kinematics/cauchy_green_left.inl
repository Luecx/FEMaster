/**
 * @file cauchy_green_left.inl
 * @brief Implements construction of the left Cauchy-Green tensor.
 *
 * The implementation reuses the `CauchyGreen` storage while preserving the
 * spatial-metric type, so b cannot be confused with C in material models.
 *
 * @see cauchy_green_left.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#pragma once

namespace fem::continuum {

/**
 * @brief Stores the spatial metric b = F F^T.
 *
 * b acts on current line elements: for a spatial direction n the inverse
 * stretch follows from 1 / lambda^2 = n . b^-1 n. All shared quantities
 * (J, invariants, V = sqrt(b)) come from the common Cauchy-Green storage; the
 * derived type only fixes the configuration so b cannot be passed where C is
 * expected.
 *
 * @param tensor Symmetric spatial metric b = F F^T.
 */
template<int N, int Order>
LeftCauchyGreen<N, Order>::LeftCauchyGreen(const Mat3& tensor)
    : Base(tensor) {}

} // namespace fem::continuum
