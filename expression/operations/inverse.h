#pragma once
#include "../graph/model/graph.h"

namespace fem::tensor_expression {

// The primitive matrix operations each produce a single graph node.
template<Expr A>
constexpr auto inverse(A a) {
    static_assert(std::same_as<typename A::shape,Shape<3,3>>);
    return Expression<Shape<3,3>>{a.graph,a.graph->unary(Operation::inverse,a.id,dimensions<Shape<3,3>>())};
}

} // namespace fem::tensor_expression
