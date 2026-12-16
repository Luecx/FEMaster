#pragma once
#include "zero.h"

namespace fem::tensor_expression {

// The derivative of a variable with respect to itself is the identity
// on its flattened components, with both original shapes retained.
template<class S>
struct UnitDerivative : Node<append_shape<S, S>> {
    using OutputShape = append_shape<S, S>;

    static constexpr auto eval() {
        Tensor<OutputShape> result;
        for (Index i = 0; i < S::size; ++i) {
            result[i * S::size + i] = 1.0;
        }
        return result;
    }

    template<class V>
    static constexpr auto diff(V) {
        return zero<append_shape<OutputShape, typename V::shape>>();
    }
};

template<Index I, class S>
struct Variable : Node<S> {
    static constexpr Index id = I;

    template<class V>
    static constexpr auto diff(V) {
        if constexpr (I == V::id) {
            static_assert(std::same_as<S, typename V::shape>);
            return UnitDerivative<S>{};
        } else {
            return zero<append_shape<S, typename V::shape>>();
        }
    }
};

template<Index I, class S>
constexpr auto variable() {
    return Variable<I, S>{};
}

} // namespace fem::tensor_expression
