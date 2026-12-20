#pragma once
#include "../graph/model/graph.h"
#include "arithmetic.h"
#include "reciprocal.h"

namespace fem::tensor_expression {

template<Expr A, Expr B> constexpr auto operator/(A a, B b) { return a*reciprocal(b); }
template<Expr A> constexpr auto operator/(A a, double b) { return a*(1.0/b); }

} // namespace fem::tensor_expression
