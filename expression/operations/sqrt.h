#pragma once
#include "../graph/model/graph.h"
#include "scalar_function.h"

namespace fem::tensor_expression {

template<Expr A> constexpr auto sqrt(A a) { return scalar_function<Operation::sqrt>(a); }

} // namespace fem::tensor_expression
