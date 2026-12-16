#pragma once
#include "add.h"

namespace fem::tensor_expression {

template<class A>
struct Negate : Node<typename A::shape, A> {
    using S = typename A::shape;

    static constexpr auto eval(const Tensor<S>& a) {
        Tensor<S> result;
        for (Index i = 0; i < S::size; ++i) {
            result[i] = -a[i];
        }
        return result;
    }

    template<class V>
    static constexpr auto diff(V v) {
        return -derivative(A{}, v);
    }
};

template<Expr A>
constexpr auto operator-(A a) {
    if constexpr (is_zero<A>) {
        return a;
    } else {
        return Negate<A>{};
    }
}

template<Expr A, Expr B>
constexpr auto operator-(A a, B b) {
    static_assert(std::same_as<typename A::shape, typename B::shape>);
    if constexpr (std::same_as<A, B>) {
        return zero<typename A::shape>();
    } else {
        return a + (-b);
    }
}

} // namespace fem::tensor_expression
