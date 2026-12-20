#pragma once
#include "../graph/model/graph.h"

namespace fem::tensor_expression {

template<Expr A>
constexpr auto determinant(A a) {
    static_assert(std::same_as<typename A::shape,Shape<3,3>>);
    return Expression<Shape<>>{a.graph,a.graph->unary(Operation::determinant,a.id,{})};
}

} // namespace fem::tensor_expression
