#pragma once
#include "../graph/model/graph.h"
#include "swap_axes.h"

namespace fem::tensor_expression {

template<Expr A>
constexpr auto transpose(A a) {
    static_assert(A::shape::rank == 2);
    return swap_axes<0,1>(a);
}

} // namespace fem::tensor_expression
