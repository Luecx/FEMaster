#pragma once
#include "../graph/model/graph.h"

namespace fem::tensor_expression {

// Scalar function Op (Sin, Sqrt, Sinc2, ...) of a scalar expression. Extra
// arguments are parameters of the operation (e.g. the order of Sinc2)
template<class Op, Expr A, class... Parameters>
constexpr auto scalar_function(A a, Parameters... parameters) {
    static_assert(A::shape::rank == 0);
    return Expression<Shape<>>{a.graph,Op::make(*a.graph,a.id,parameters...)};
}

} // namespace fem::tensor_expression
