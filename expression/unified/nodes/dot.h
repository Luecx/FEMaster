#pragma once
#include "../core/bilinear.h"

namespace fem::tensor_expression {

template<class S>
struct DotOp {
    using lhs = S;
    using rhs = S;
    using output = Shape<>;

    template<class Left, class Right, class Write>
    static constexpr void apply(Left a, Right b, Write out) {
        double sum = 0;
        for (Index i = 0; i < S::size; ++i) {
            sum += a(i) * b(i);
        }
        out(0, sum);
    }
};

template<Expr A, Expr B>
constexpr auto dot(A a, B b) {
    static_assert(std::same_as<typename A::shape, typename B::shape>);
    return bilinear<DotOp<typename A::shape>>(a, b);
}

} // namespace fem::tensor_expression
