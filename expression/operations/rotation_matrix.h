#pragma once
#include "rotate.h"
#include "row.h"
#include "swap_axes.h"
#include "stack.h"
namespace fem::tensor_expression {
template<Expr A>
constexpr auto rotation_matrix(A theta) {
    auto I=theta.graph->template identity<3>();
    return transpose(stack(rotate(theta,row<0>(I)),
                           rotate(theta,row<1>(I)),
                           rotate(theta,row<2>(I))));
}
}
