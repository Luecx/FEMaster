#pragma once
#include "bilinear.h"

namespace fem::tensor_expression {

/**
 * @brief Full contraction of two tensors of equal shape (Frobenius product).
 */
struct Dot : Bilinear<Dot> {
    constexpr bool operator==(const Dot&) const = default;

    // Scalar; both shapes must be equal
    static constexpr Dimensions shape(Dimensions left, Dimensions right);

    // c = sum_k a_k * b_k
    template<class Visit>
    static constexpr void terms(const Dimensions& left, const Dimensions& right, Index i, Visit visit);

    // One term per operand coefficient
    constexpr Index width() const { return left.size(); }

    // abar += bar * b, bbar += bar * a
    constexpr void adjoint(Adjoints& adjoints, NodeId self, NodeId bar) const;
};

// Frontend: full contraction <a, b>
template<Expr A, Expr B>
constexpr auto dot(A a, B b) { return Dot::expression(a, b); }

} // namespace fem::tensor_expression
