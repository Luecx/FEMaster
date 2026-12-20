#pragma once
#include "../shape.h"

namespace fem::tensor_expression {

class Graph;

template<class S>
struct Expression {
    using shape = S;
    static constexpr Index size = S::size;
    Graph* graph;
    NodeId id;
};

template<class T>
concept Expr = requires(T t) { typename T::shape; t.graph; t.id; };

} // namespace fem::tensor_expression
