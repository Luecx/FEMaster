#pragma once
#include "../graph/model/graph.h"
#include "product.h"

namespace fem::tensor_expression {

template<Expr A, Expr B> constexpr auto dot(A a, B b) { return product<Operation::dot>(a,b); }

} // namespace fem::tensor_expression
