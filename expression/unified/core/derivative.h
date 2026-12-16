#pragma once
#include "../nodes/reshape.h"

namespace fem::tensor_expression {

template<Expr F, class V>
constexpr auto jacobian(F f, V v) {
    return reshape<Shape<F::size, V::size>>(derivative(f, v));
}

template<Expr F, class V>
constexpr auto hessian(F f, V v) {
    static_assert(F::shape::rank == 0);
    return reshape<Shape<V::size, V::size>>(derivative(derivative(f, v), v));
}

} // namespace fem::tensor_expression
