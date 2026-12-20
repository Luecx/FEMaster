#pragma once
#include "../../../expression.h"
#include "../tensor/row.h"

namespace unified_shell::complete {
using namespace fem::tensor_expression;

template<Index I,Expr Q,Expr X>
constexpr auto position(Q q,X x) { return row<I>(x)+slice<6*I,3>(q); }
}
