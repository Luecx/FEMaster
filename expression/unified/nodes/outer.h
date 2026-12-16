#pragma once
#include "../core/bilinear.h"

namespace fem::tensor_expression {

template<class A, class B>
struct OuterOp {
    using lhs = A;
    using rhs = B;
    using output = append_shape<A, B>;

    template<class Left, class Right, class Write>
    static constexpr void apply(Left a, Right b, Write out) {
        for (Index i = 0; i < A::size; ++i) {
            for (Index j = 0; j < B::size; ++j) {
                out(i * B::size + j, a(i) * b(j));
            }
        }
    }
};

template<Expr A, Expr B>
constexpr auto outer(A a, B b) {
    return bilinear<OuterOp<typename A::shape, typename B::shape>>(a, b);
}

} // namespace fem::tensor_expression
