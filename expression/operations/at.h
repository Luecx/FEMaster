#pragma once
#include "../graph/model/graph.h"

namespace fem::tensor_expression {

template<Index I, Expr A>
constexpr auto at(A a) {
    static_assert(I < A::size);
    return Expression<Shape<>>{a.graph,Slice::make(*a.graph,a.id,{},I)};
}

} // namespace fem::tensor_expression
