#pragma once
#include "../graph/model/graph.h"
#include "add.h"

namespace fem::tensor_expression {

template<Expr A>
constexpr auto operator-(A a) {
    return Expression<typename A::shape>{a.graph,Negate::make(*a.graph,a.id)};
}

template<Expr A, Expr B>
constexpr auto operator-(A a, B b) { return a + (-b); }

} // namespace fem::tensor_expression
