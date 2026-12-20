#pragma once
#include "../graph/model/graph.h"
#include "shape_of.h"
#include "common_graph.h"

namespace fem::tensor_expression {

template<Operation Op, Expr A, Expr B>
constexpr auto product(A a, B b) {
    constexpr auto shape = bilinear_shape(Op,dimensions<typename A::shape>(),dimensions<typename B::shape>());
    auto& g = common_graph(a,b);
    return Expression<ShapeOf<shape>>{&g,g.bilinear(Op,a.id,b.id)};
}

} // namespace fem::tensor_expression
