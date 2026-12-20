#pragma once
#include "../graph/model/graph.h"
#include "scalar_function.h"

namespace fem::tensor_expression {

template<Expr A> constexpr auto cos(A a) { return scalar_function<Operation::cos>(a); }

} // namespace fem::tensor_expression
