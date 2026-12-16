#pragma once
#include "shape.h"
#include <cmath>

namespace fem::tensor_expression {

// Rodrigues coefficients as functions of x = theta dot theta.
// sinc2(x) = sin(sqrt(x))/sqrt(x)
// cosc2(x) = (1-cos(sqrt(x)))/x
// The series avoids cancellation at zero rotation.
template<bool Sinc, Index Order>
double rodrigues_coefficient(double x) {
    static_assert(Order <= 2, "SO(3) derivatives currently supported up to order two");
    if (x < 0.25) {
        constexpr Index offset = Sinc ? 1 : 2;
        double term = 1;
        for (Index k = 2; k <= 2*Order + offset; ++k) {
            term /= k;
        }
        if constexpr (Order == 1) term = -term;
        if constexpr (Order == 2) term *= 2;
        double sum = term;
        for (Index n = Order; n < Order + 10; ++n) {
            term *= -x * double(n+1)
                  / (double(n+1-Order) * double(2*n+offset+1) * double(2*n+offset+2));
            sum += term;
        }
        return sum;
    }

    const double r = std::sqrt(x);
    const double s = std::sin(r);
    const double c = std::cos(r);
    if constexpr (Sinc) {
        if constexpr (Order == 0) return s/r;
        if constexpr (Order == 1) return (r*c-s)/(2*x*r);
        return (-x*s-3*r*c+3*s)/(4*x*x*r);
    } else {
        if constexpr (Order == 0) return (1-c)/x;
        if constexpr (Order == 1) return (0.5*r*s+c-1)/(x*x);
        return (x*c-5*r*s-8*c+8)/(4*x*x*x);
    }
}

} // namespace fem::tensor_expression
