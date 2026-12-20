#pragma once
#include "../graph/model/graph.h"
#include "shape_of.h"

namespace fem::tensor_expression {

template<Index First, Index Second, Expr A>
constexpr auto swap_axes(A a) {
    static_assert(First < A::shape::rank && Second < A::shape::rank);
    constexpr auto shape = [] {
        auto s = dimensions<typename A::shape>();
        std::swap(s.dims[First],s.dims[Second]);
        return s;
    }();
    return Expression<ShapeOf<shape>>{a.graph,a.graph->structural(Operation::swap_axes,a.id,shape,First,Second)};
}

} // namespace fem::tensor_expression
