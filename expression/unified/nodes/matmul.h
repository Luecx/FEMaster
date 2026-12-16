#pragma once
#include "hadamard.h"

namespace fem::tensor_expression {

template<class A, class B>
struct MatMulOp {
    using lhs = A;
    using rhs = B;
    static_assert(A::rank == 2 && (B::rank == 1 || B::rank == 2));
    static_assert(A::dims[1] == B::dims[0]);

    static constexpr Index rows = A::dims[0];
    static constexpr Index inner = A::dims[1];
    static constexpr Index cols = B::size / inner;
    using output = std::conditional_t<B::rank == 1, Shape<rows>, Shape<rows, cols>>;

    template<class Left, class Right, class Write>
    static constexpr void apply(Left a, Right b, Write out) {
        for (Index i = 0; i < rows; ++i) {
            for (Index j = 0; j < cols; ++j) {
                double sum = 0;
                for (Index k = 0; k < inner; ++k) {
                    sum += a(i * inner + k) * b(k * cols + j);
                }
                out(i * cols + j, sum);
            }
        }
    }
};

template<Expr A, Expr B>
constexpr auto matmul(A a, B b) {
    return bilinear<MatMulOp<typename A::shape, typename B::shape>>(a, b);
}

template<Expr A, Expr B>
constexpr auto operator*(A a, B b) {
    if constexpr (A::shape::rank == 0 || B::shape::rank == 0) {
        return hadamard(a, b);
    } else {
        return matmul(a, b);
    }
}

} // namespace fem::tensor_expression
