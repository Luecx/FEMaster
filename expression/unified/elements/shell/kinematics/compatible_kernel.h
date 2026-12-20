#pragma once
#include "../../../expression.h"
#include "metric.h"

namespace unified_shell {
using namespace fem::tensor_expression;

inline constexpr auto compatible_kernel=[](Graph& g) {
    auto y=g.variable<8,3>();
    auto nr=g.variable<4>(),ns=g.variable<4>(),n=g.variable<4>();
    auto E=metric(y,nr,ns,n);
    return outputs(E,jacobian(E,y));
};
}
