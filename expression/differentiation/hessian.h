#pragma once
#include "../graph/model/graph.h"
#include "jacobian.h"
#include "../operations/symmetric.h"

namespace fem::tensor_expression {

template<Expr F, Expr V>
constexpr auto hessian(F f, V v) {
    static_assert(F::shape::rank == 0);
    return symmetric(reshape<Shape<V::size,V::size>>(derivative(derivative(f,v),v)));
}

} // namespace fem::tensor_expression
