#pragma once
#include "bilinear.h"

namespace fem::tensor_expression {

/**
 * @brief Cross product of two 3-vectors.
 */
struct Cross : Bilinear<Cross> {
    constexpr bool operator==(const Cross&) const = default;

    // (3) x (3) -> (3)
    static constexpr Dimensions shape(Dimensions left, Dimensions right);

    // c_i = a_j b_k - a_k b_j with (i, j, k) cyclic
    template<class Visit>
    static constexpr void terms(const Dimensions& left, const Dimensions& right, Index i, Visit visit);

    // Two terms per coefficient
    constexpr Index width() const { return 2; }

    // abar += b x bar, bbar += bar x a
    constexpr void adjoint(Adjoints& adjoints, NodeId self, NodeId bar) const;
};

// Frontend: cross product of two 3-vectors
template<Expr A, Expr B>
constexpr auto cross(A a, B b) { return Cross::expression(a, b); }

} // namespace fem::tensor_expression
