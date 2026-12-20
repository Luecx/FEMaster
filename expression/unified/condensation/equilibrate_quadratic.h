#pragma once
#include "linear_solve.h"
namespace fem::tensor_expression {
// Exact local equilibrium if the potential is quadratic in the internal
// variable. Call the local residual/tangent kernel at alpha=0 first.
template<Index A>
auto equilibrate_quadratic(const std::array<double,A>& residual,const std::array<double,A*A>& tangent) {
    auto rhs=residual;
    for(double& x:rhs)x=-x;
    return linear_solve<A,1>(tangent,rhs);
}
}
