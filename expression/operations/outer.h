#pragma once
#include "../graph/model/graph.h"
#include "product.h"

namespace fem::tensor_expression {

template<Expr A, Expr B> constexpr auto outer(A a, B b) { return product<Operation::outer>(a,b); }

} // namespace fem::tensor_expression
