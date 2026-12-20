#pragma once
#include "../../../expression.h"
#include "gamma.h"

namespace unified_shell {
using namespace fem::tensor_expression;

inline constexpr auto drilling_hessian=[](Graph& g) {
    auto y=g.variable<12>();
    auto na=g.variable<4>(),nb=g.variable<4>(),n=g.variable<4>();
    return outputs(contracted_hessian(gamma(y,na,nb,n),y,g.constant(1.)));
};
}
