#pragma once
#include "../../../expression.h"

namespace unified_brick {
using namespace fem::tensor_expression;
// Common reference mapping.
constexpr auto reference_mapping(Graph& g,auto X,auto xi) {
    // Evaluate the eight trilinear shape functions together as a vector.
    auto m = g.constant(-1.);
    auto p = g.constant(1.);
    auto r = stack(m,p,p,m,m,p,p,m);
    auto s = stack(m,m,p,p,m,m,p,p);
    auto t = stack(m,m,m,m,p,p,p,p);
    auto N = 0.125*hadamard(hadamard(1.+r*at<0>(xi),1.+s*at<1>(xi)),1.+t*at<2>(xi));
    auto dN = derivative(N,xi);
    auto J0 = transpose(X)*dN;
    auto grad = dN*inverse(J0);
    return std::pair{grad,J0};
}
}
