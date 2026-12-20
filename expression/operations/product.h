#pragma once
#include "../graph/model/graph.h"
#include "shape_of.h"
#include "common_graph.h"

namespace fem::tensor_expression {

// Bilinear product Op (Hadamard, Matmul, Dot, ...) with a static result shape
template<class Op, Expr A, Expr B>
constexpr auto product(A a, B b) {
    constexpr auto shape = Op::shape(dimensions<typename A::shape>(),dimensions<typename B::shape>());
    auto& g = common_graph(a,b);
    return Expression<ShapeOf<shape>>{&g,Op::make(g,a.id,b.id)};
}

} // namespace fem::tensor_expression
