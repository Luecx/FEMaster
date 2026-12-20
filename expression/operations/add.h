#pragma once
#include "../graph/model/graph.h"
#include "common_graph.h"
#include <concepts>

namespace fem::tensor_expression {

template<Expr A, Expr B>
constexpr auto operator+(A a, B b) {
    static_assert(std::same_as<typename A::shape,typename B::shape>);
    auto& g = common_graph(a,b);
    return Expression<typename A::shape>{&g,Add::make(g,a.id,b.id)};
}

} // namespace fem::tensor_expression
