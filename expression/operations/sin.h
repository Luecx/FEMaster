#pragma once
#include "../graph/model/graph.h"
#include "scalar_function.h"

namespace fem::tensor_expression {

template<Expr A> constexpr auto sin(A a) { return scalar_function<Sin>(a); }

} // namespace fem::tensor_expression
