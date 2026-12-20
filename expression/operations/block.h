#pragma once
#include "../graph/model/graph.h"
#include "concatenate.h"

namespace fem::tensor_expression {

template<Expr... A> constexpr auto block_row(A... a) { return concatenate<1>(a...); }
template<Expr... A> constexpr auto block_matrix(A... a) { return concatenate<0>(a...); }

} // namespace fem::tensor_expression
