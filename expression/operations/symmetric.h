#pragma once
#include "../graph/model/graph.h"

namespace fem::tensor_expression {

template<Expr A>
constexpr auto symmetric(A a) {
    using S = typename A::shape;
    static_assert(S::rank == 2 && S::dims[0] == S::dims[1]);
    return Expression<S>{a.graph,a.graph->structural(Operation::symmetric,a.id,dimensions<S>(),S::dims[0])};
}

} // namespace fem::tensor_expression
