#pragma once
#include "../graph.h"
#include "common_graph.h"
#include "../pullback.h"

namespace fem::tensor_expression {

template<Expr F, Expr V, Expr S>
constexpr auto pullback(F f,V v,S seed) {
    static_assert(std::same_as<typename F::shape,typename S::shape>);
    auto& g=common_graph(f,v,seed);
    return Expression<typename V::shape>{&g,pullback_id(g,f.id,v.id,seed.id)};
}

} // namespace fem::tensor_expression
