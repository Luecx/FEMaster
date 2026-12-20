#pragma once
#include "../../../expression.h"
#include "metric.h"

namespace unified_shell {
using namespace fem::tensor_expression;

// Cartesian components are independent and identical: a single 8x8
// contracted Hessian represents the full Cartesian 24x24 Hessian.
inline constexpr auto geometric_kernel=[](Graph& g) {
    auto y=g.variable<8>();
    auto nr=g.variable<4>(),ns=g.variable<4>(),n=g.variable<4>();
    auto S=g.variable<8>();
    return outputs(contracted_hessian(metric(y,nr,ns,n),y,S));
};
}
