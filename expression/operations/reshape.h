#pragma once
#include "../graph/model/graph.h"

namespace fem::tensor_expression {

template<class S, Expr A>
constexpr auto reshape(A a) {
    static_assert(S::size == A::size);
    return Expression<S>{a.graph,a.graph->reshape(a.id,dimensions<S>())};
}

} // namespace fem::tensor_expression
