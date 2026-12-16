#pragma once
#include "zero.h"

namespace fem::tensor_expression {

template<Index N>
struct Identity : Node<Shape<N, N>> {
    static constexpr auto eval() {
        Tensor<Shape<N, N>> result;
        for (Index i = 0; i < N; ++i) {
            result(i, i) = 1.0;
        }
        return result;
    }

    template<class V>
    static constexpr auto diff(V) {
        return zero<append_shape<Shape<N, N>, typename V::shape>>();
    }
};

template<Index N>
constexpr auto identity() {
    return Identity<N>{};
}

} // namespace fem::tensor_expression
