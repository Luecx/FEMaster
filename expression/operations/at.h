#pragma once
#include "../graph/model/graph.h"

namespace fem::tensor_expression {

template<Index I, Expr A>
constexpr auto at(A a) {
    static_assert(I < A::size);
    return Expression<Shape<>>{a.graph,a.graph->slice(a.id,{},I)};
}

} // namespace fem::tensor_expression
