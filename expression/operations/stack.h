#pragma once
#include "../graph/model/graph.h"
#include "common_graph.h"
#include <concepts>

namespace fem::tensor_expression {

template<Expr A, Expr... B>
constexpr auto stack(A a, B... b) {
    static_assert((std::same_as<typename A::shape,typename B::shape> && ...));
    using S = append_shape<Shape<1+sizeof...(B)>,typename A::shape>;
    auto& g = common_graph(a,b...);
    const std::array<NodeId,1+sizeof...(B)> ids{a.id,b.id...};
    return Expression<S>{&g,g.join(Operation::stack,ids.data(),ids.size())};
}

} // namespace fem::tensor_expression
