#pragma once
#include "zero.h"

namespace fem::tensor_expression {

template<class A, class B>
struct Add : Node<typename A::shape, A, B> {
    using S = typename A::shape;
    static_assert(std::same_as<S, typename B::shape>);

    static constexpr auto eval(const Tensor<S>& a, const Tensor<S>& b) {
        Tensor<S> result;
        for (Index i = 0; i < S::size; ++i) {
            result[i] = a[i] + b[i];
        }
        return result;
    }

    template<class V>
    static constexpr auto diff(V v) {
        return derivative(A{}, v) + derivative(B{}, v);
    }
};

template<Expr A, Expr B>
constexpr auto operator+(A a, B b) {
    static_assert(std::same_as<typename A::shape, typename B::shape>);
    if constexpr (is_zero<A>) {
        return b;
    } else if constexpr (is_zero<B>) {
        return a;
    } else {
        return Add<A, B>{};
    }
}

} // namespace fem::tensor_expression
