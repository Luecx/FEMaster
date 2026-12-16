#pragma once
#include "../core/node.h"

namespace fem::tensor_expression {

template<class S>
struct Zero : Node<S> {
    static constexpr auto eval() {
        return Tensor<S>{};
    }

    template<class V>
    static constexpr auto diff(V) {
        return Zero<append_shape<S, typename V::shape>>{};
    }
};

template<class S>
constexpr auto zero() {
    return Zero<S>{};
}

template<class T>
inline constexpr bool is_zero = false;

template<class S>
inline constexpr bool is_zero<Zero<S>> = true;

} // namespace fem::tensor_expression
