#pragma once
#include "../graph/model/graph.h"
#include "scalar_function.h"

namespace fem::tensor_expression {

template<Expr A> constexpr auto reciprocal(A a) { return scalar_function<Operation::reciprocal>(a); }

} // namespace fem::tensor_expression
