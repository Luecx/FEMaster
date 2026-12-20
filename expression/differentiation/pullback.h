#pragma once
#include "../graph/model/graph.h"
#include "../operations/common_graph.h"

namespace fem::tensor_expression {

// Reverse-mode vector-Jacobian product seed^T df/dv (see Adjoints)
template<Expr F, Expr V, Expr S>
constexpr auto pullback(F f,V v,S seed) {
    static_assert(std::same_as<typename F::shape,typename S::shape>);
    auto& g=common_graph(f,v,seed);
    return Expression<typename V::shape>{&g,Adjoints::run(g,f.id,v.id,seed.id)};
}

} // namespace fem::tensor_expression
