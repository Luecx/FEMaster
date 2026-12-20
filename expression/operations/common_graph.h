#pragma once
#include "../graph/model/expression.h"
#include <stdexcept>

namespace fem::tensor_expression {

template<Expr A, Expr... B>
constexpr Graph& common_graph(A a, B... b) {
    if (!((a.graph == b.graph) && ...)) throw std::logic_error("expressions belong to different graphs");
    return *a.graph;
}

} // namespace fem::tensor_expression
