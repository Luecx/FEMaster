#pragma once
#include "../graph/model/graph.h"
#include "shape_of.h"
#include "common_graph.h"

namespace fem::tensor_expression {

template<Index Axis, Expr A, Expr... B>
constexpr auto concatenate(A a, B... b) {
    constexpr auto shape = [] {
        auto s = dimensions<typename A::shape>();
        static_assert(Axis < A::shape::rank);
        const auto append_shape = [&](Dimensions t) {
            if (t.rank != s.rank) throw std::logic_error("concat rank mismatch");
            for (Index i = 0; i < s.rank; ++i)
                if (i != Axis && s.dims[i] != t.dims[i]) throw std::logic_error("concat shape mismatch");
            s.dims[Axis] += t.dims[Axis];
        };
        (append_shape(dimensions<typename B::shape>()), ...);
        return s;
    }();
    auto& g = common_graph(a,b...);
    const std::array<NodeId,1+sizeof...(B)> ids{a.id,b.id...};
    return Expression<ShapeOf<shape>>{&g,g.join(Operation::concatenate,ids.data(),ids.size(),Axis)};
}

} // namespace fem::tensor_expression
