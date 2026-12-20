#pragma once
#include "../graph/model/graph.h"

namespace fem::tensor_expression {

template<Index Start, Index Count, Expr A>
constexpr auto slice(A a) {
    static_assert(Start+Count <= A::size);
    using S = Shape<Count>;
    return Expression<S>{a.graph,Slice::make(*a.graph,a.id,dimensions<S>(),Start)};
}

} // namespace fem::tensor_expression
