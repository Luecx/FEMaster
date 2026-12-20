#pragma once
#include "../../../expression.h"
#include "../../../operations/row.h"

namespace unified_shell::complete {
using namespace fem::tensor_expression;

template<Index I,Expr Q>
constexpr auto rotation(Q q) {
    return rotation_matrix(slice<6*I+3,3>(q));
}
}
