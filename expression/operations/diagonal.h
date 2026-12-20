#pragma once
#include "../graph/model/graph.h"

namespace fem::tensor_expression {

template<Expr A>
constexpr auto diagonal(A a) {
    static_assert(A::shape::rank == 1);
    using S = Shape<A::size,A::size>;
    return Expression<S>{a.graph,a.graph->structural(Operation::diagonal,a.id,dimensions<S>(),A::size)};
}

} // namespace fem::tensor_expression
