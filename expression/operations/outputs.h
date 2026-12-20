#pragma once
#include "../graph/model/graph.h"
#include "common_graph.h"

namespace fem::tensor_expression {

template<Expr A, Expr... B>
constexpr auto outputs(A a, B... b) {
    common_graph(a,b...);
    return std::array<NodeId,1+sizeof...(B)>{a.id,b.id...};
}

} // namespace fem::tensor_expression
