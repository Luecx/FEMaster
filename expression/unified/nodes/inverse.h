#pragma once
#include "block.h"
#include "slice.h"
#include "reciprocal.h"

namespace fem::tensor_expression {

// Cofactors of a 3x3 matrix. The determinant and inverse are composed
// of ordinary expression nodes, so no additional derivative rules are needed.
template<Index I, Index J, Index K, Index L, Expr A>
constexpr auto minor(A a) {
    return at<I>(a) * at<J>(a) - at<K>(a) * at<L>(a);
}

template<Expr A>
constexpr auto adjugate(A a) {
    static_assert(std::same_as<typename A::shape, Shape<3, 3>>);
    return reshape<Shape<3, 3>>(stack(
        minor<4,8,5,7>(a), minor<2,7,1,8>(a), minor<1,5,2,4>(a),
        minor<5,6,3,8>(a), minor<0,8,2,6>(a), minor<2,3,0,5>(a),
        minor<3,7,4,6>(a), minor<1,6,0,7>(a), minor<0,4,1,3>(a)
    ));
}

template<Expr A>
constexpr auto determinant(A a) {
    const auto adj = adjugate(a);
    return at<0>(a) * at<0>(adj)
         + at<1>(a) * at<3>(adj)
         + at<2>(a) * at<6>(adj);
}

template<Expr A>
constexpr auto inverse(A a) {
    return adjugate(a) / determinant(a);
}

} // namespace fem::tensor_expression
