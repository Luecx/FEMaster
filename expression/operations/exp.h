#pragma once
#include "../graph/model/graph.h"
#include "scalar_function.h"

namespace fem::tensor_expression {

template<Expr A> constexpr auto exp(A a) { return scalar_function<Operation::exp>(a); }

} // namespace fem::tensor_expression
