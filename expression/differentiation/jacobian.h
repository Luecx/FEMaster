#pragma once
#include "../graph/model/graph.h"
#include "../operations/reshape.h"
#include "derivative.h"

namespace fem::tensor_expression {

template<Expr F, Expr V>
constexpr auto jacobian(F f, V v) { return reshape<Shape<F::size,V::size>>(derivative(f,v)); }

} // namespace fem::tensor_expression
