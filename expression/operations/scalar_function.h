#pragma once
#include "../graph/model/graph.h"

namespace fem::tensor_expression {

template<Operation Op, Expr A>
constexpr auto scalar_function(A a, Index order = 0) {
    static_assert(A::shape::rank == 0);
    return Expression<Shape<>>{a.graph,a.graph->unary(Op,a.id,{},order)};
}

} // namespace fem::tensor_expression
