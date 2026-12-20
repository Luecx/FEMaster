#pragma once
#include "bilinear.h"

namespace fem::tensor_expression {

/**
 * @brief Cofactor matrix of a 3 x 3 matrix, written as a bilinear form.
 *
 * cof(A) is quadratic in A. As a bilinear form cof(A, B) with both operands
 * equal to A it fits the product machinery: its derivative follows from the
 * product rule and its coefficients are sums of two products. It is used by
 * the derivative of the determinant, d(det A) = <cof(A), dA>.
 */
struct Cofactor : Bilinear<Cofactor> {
    constexpr bool operator==(const Cofactor&) const = default;

    // (3, 3) x (3, 3) -> (3, 3)
    static constexpr Dimensions shape(Dimensions left, Dimensions right);

    // 2 x 2 minors of the cyclically following rows and columns
    template<class Visit>
    static constexpr void terms(const Dimensions& left, const Dimensions& right, Index i, Visit visit);

    // Two terms per coefficient
    constexpr Index width() const { return 2; }

    // Numerical cofactor matrix of a flat 3 x 3 matrix
    static constexpr std::array<double, 9> evaluate(const double* a);
};

} // namespace fem::tensor_expression
