#pragma once
#include "bilinear.h"

namespace fem::tensor_expression {

/**
 * @brief Outer (tensor) product, c_(j, k) = a_j * b_k.
 *
 * The result shape is (shape(a), shape(b)). One term per coefficient, so the
 * default width() of Operation applies. There is no reverse rule yet.
 */
struct Outer : Bilinear<Outer> {
    constexpr bool operator==(const Outer&) const = default;

    // (shape(a), shape(b))
    static constexpr Dimensions shape(Dimensions left, Dimensions right);

    // c_i = a_(i / size(b)) * b_(i % size(b))
    template<class Visit>
    static constexpr void terms(const Dimensions& left, const Dimensions& right, Index i, Visit visit);
};

// Frontend: outer product a (x) b
template<Expr A, Expr B>
constexpr auto outer(A a, B b) { return Outer::expression(a, b); }

} // namespace fem::tensor_expression
