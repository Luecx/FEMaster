#pragma once
#include "../../../expression.h"
#include "../../../operations/row.h"
#include "../kinematics/metric.h"

namespace unified_shell::complete {
using namespace fem::tensor_expression;

template<Index I,Expr Y,Expr N,Expr E0>
constexpr auto raw(Y y,N n,N nr,N ns,E0 ref) {
    return metric(y,row<I>(nr),row<I>(ns),row<I>(n))-row<I>(ref);
}
}
