#pragma once
#include "zero.h"

namespace fem::tensor_expression {

template<long N, long D = 1>
struct Constant : Node<Shape<>> {
    static_assert(D != 0);

    static constexpr auto eval() {
        return Tensor<Shape<>>{{double(N) / double(D)}};
    }

    template<class V>
    static constexpr auto diff(V) {
        return zero<typename V::shape>();
    }
};

template<long N, long D = 1>
constexpr auto constant() {
    static_assert(D != 0);
    if constexpr (N == 0) {
        return zero<Shape<>>();
    } else {
        return Constant<N, D>{};
    }
}

} // namespace fem::tensor_expression
