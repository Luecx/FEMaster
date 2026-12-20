#pragma once
#include "../../../expression.h"
#include "gamma.h"

namespace unified_shell {
using namespace fem::tensor_expression;

inline constexpr auto drilling_kernel=[](Graph& g) {
    auto y=g.variable<12,3>();
    auto na=g.variable<4>(),nb=g.variable<4>(),n=g.variable<4>();
    auto v=gamma(y,na,nb,n);
    return outputs(v,pullback(v,y,g.constant(1.)));
};
}
