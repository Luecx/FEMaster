#pragma once
#include "zero.h"

namespace fem::tensor_expression {

template<class A, class S>
struct Reshape : Node<S, A> {
    using InputShape = typename A::shape;
    using OutputShape = S;
    static_assert(InputShape::size == OutputShape::size);

    static constexpr auto eval(const Tensor<InputShape>& a) {
        Tensor<OutputShape> result;
        result.values = a.values;
        return result;
    }

    template<class V>
    static constexpr auto diff(V v) {
        using DerivativeShape = append_shape<OutputShape, typename V::shape>;
        auto da = derivative(A{}, v);
        if constexpr (is_zero<decltype(da)>) {
            return zero<DerivativeShape>();
        } else {
            return Reshape<decltype(da), DerivativeShape>{};
        }
    }
};

template<class S, Expr A>
constexpr auto reshape(A a) {
    static_assert(S::size == A::size);
    if constexpr (is_zero<A>) {
        return zero<S>();
    } else if constexpr (std::same_as<S, typename A::shape>) {
        return a;
    } else {
        return Reshape<A, S>{};
    }
}

} // namespace fem::tensor_expression
