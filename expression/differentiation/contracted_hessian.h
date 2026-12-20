#pragma once
#include "../graph/model/graph.h"
#include "pullback.h"
#include "derivative.h"
#include "../operations/reshape.h"
#include "../operations/symmetric.h"

namespace fem::tensor_expression {

// Hessian of <seed, f(v)> with seed treated as a fixed input. Differentiate
// the already contracted gradient, not the full component Hessian of f.
template<Expr F, Expr V, Expr S>
constexpr auto contracted_hessian(F f,V v,S seed) {
    auto& g=common_graph(f,v,seed);
    if (g.node(seed.id).dependencies & g.node(v.id).dependencies)
        throw std::logic_error("contracted Hessian requires an independent seed");
    return symmetric(reshape<Shape<V::size,V::size>>(derivative(pullback(f,v,seed),v)));
}

} // namespace fem::tensor_expression
