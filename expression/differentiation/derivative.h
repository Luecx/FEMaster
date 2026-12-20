#pragma once
#include "../graph/model/graph.h"
#include "../operations/common_graph.h"

namespace fem::tensor_expression {

template<Expr F, Expr V>
constexpr auto derivative(F f, V v) {
    auto& g = common_graph(f,v);
    using S = append_shape<typename F::shape,typename V::shape>;
    return Expression<S>{&g,g.differentiate(f.id,v.id)};
}

} // namespace fem::tensor_expression
