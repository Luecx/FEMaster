#pragma once
#include "../core/bilinear.h"

namespace fem::tensor_expression {

template<class A, class B>
struct HadamardOp {
    using lhs = A;
    using rhs = B;
    static_assert(A::rank == 0 || B::rank == 0 || std::same_as<A, B>);
    using output = std::conditional_t<A::rank == 0, B, A>;

    template<class Left, class Right, class Write>
    static constexpr void apply(Left a, Right b, Write out) {
        for (Index i = 0; i < output::size; ++i) {
            out(i, a(A::rank == 0 ? 0 : i) * b(B::rank == 0 ? 0 : i));
        }
    }
};

template<Expr A, Expr B>
constexpr auto hadamard(A a, B b) {
    return bilinear<HadamardOp<typename A::shape, typename B::shape>>(a, b);
}

} // namespace fem::tensor_expression
