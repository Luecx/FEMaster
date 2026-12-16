#pragma once
#include "zero.h"

namespace fem::tensor_expression {

template<class A, Index N, class Tail = Shape<>>
struct Diagonal : Node<append_shape<Shape<N, N>, Tail>, A> {
    using InputShape = typename A::shape;
    using OutputShape = append_shape<Shape<N, N>, Tail>;
    static_assert(std::same_as<InputShape, append_shape<Shape<N>, Tail>>);

    static constexpr auto eval(const Tensor<InputShape>& a) {
        Tensor<OutputShape> result;
        for (Index i = 0; i < N; ++i) {
            for (Index d = 0; d < Tail::size; ++d) {
                result[(i * N + i) * Tail::size + d] = a[i * Tail::size + d];
            }
        }
        return result;
    }

    template<class V>
    static constexpr auto diff(V v) {
        using NewTail = append_shape<Tail, typename V::shape>;
        auto da = derivative(A{}, v);
        if constexpr (is_zero<decltype(da)>) {
            return zero<append_shape<Shape<N, N>, NewTail>>();
        } else {
            return Diagonal<decltype(da), N, NewTail>{};
        }
    }
};

template<Expr A>
constexpr auto diagonal(A) {
    static_assert(A::shape::rank == 1);
    if constexpr (is_zero<A>) {
        return zero<Shape<A::size, A::size>>();
    } else {
        return Diagonal<A, A::size>{};
    }
}

} // namespace fem::tensor_expression
