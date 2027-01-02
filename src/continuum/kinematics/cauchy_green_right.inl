/**
 * @file cauchy_green_right.inl
 * @brief Implements the right Cauchy-Green tensor and its strain conversions.
 *
 * Green-Lagrange strain is a linear function of C. Hencky strain requires the
 * matrix logarithm, which is evaluated spectrally in the source file.
 *
 * @see cauchy_green_right.h
 * @see cauchy_green_right.cpp
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#pragma once

#include "../strain/strain_green_lagrange.h"
#include "../strain/strain_hencky.h"

namespace fem::continuum {

// Preserves the material-metric type while using the common Cauchy-Green storage.
template<int N, int Order>
RightCauchyGreen<N, Order>::RightCauchyGreen(const Mat3& tensor)
    : Base(tensor) {}

/**
 * @brief Green-Lagrange strain E = 0.5 * (C - I).
 *
 * The change of the squared length of a reference line element is
 *
 *     |dx|^2 - |dX|^2 = dX . (C - I) dX = 2 dX . E dX,
 *
 * so E measures exactly that change and vanishes in the undeformed state
 * C = I. With F = I + grad(u),
 *
 *     E = 0.5 * (grad(u) + grad(u)^T + grad(u)^T grad(u)),
 *
 * whose linear part is the infinitesimal strain. This is why linear analyses
 * need no separate small-strain measure: they use the tangent of E about u = 0.
 * The map from C to E is linear, so every derivative row is halved.
 *
 * @return Total Green-Lagrange strain in the reference basis.
 */
template<int N, int Order>
GreenLagrangeStrain<N, Order> RightCauchyGreen<N, Order>::green_lagrange() const {
    // Subtract the undeformed metric and halve the difference
    GreenLagrangeStrain<N, Order> out(Mat3(Precision(0.5) * (this->tensor() - Mat3::Identity())));

    // dE = 0.5 dC and d2E = 0.5 d2C
    detail::linear_derivatives(out, *this, Precision(0.5) * Mat6::Identity());
    return out;
}

} // namespace fem::continuum
