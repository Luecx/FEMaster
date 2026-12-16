#pragma once
#include "matmul.h"
#include "negate.h"

namespace fem::tensor_expression {

template<class A>
struct Reciprocal : Node<Shape<>, A> {
    static_assert(A::shape::rank == 0);

    static auto eval(const Tensor<Shape<>>& a) {
        return Tensor<Shape<>>{{1.0 / a[0]}};
    }

    template<class V>
    static constexpr auto diff(V v) {
        return -(Reciprocal{} * Reciprocal{}) * derivative(A{}, v);
    }
};

template<Expr A, Expr B>
constexpr auto operator/(A a, B) {
    return a * Reciprocal<B>{};
}

} // namespace fem::tensor_expression
