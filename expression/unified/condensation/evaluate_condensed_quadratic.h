#pragma once
#include "equilibrate_quadratic.h"
#include "condense_system.h"
namespace fem::tensor_expression {
// Complete local elimination for potentials quadratic in alpha. The two
// callbacks are numerical kernels generated from stationarity/condense.
// Extra outputs (energy, strain, etc.) may be captured by the full callback.
template<Index Q,Index A,class Local,class Full>
auto evaluate_condensed_quadratic(Local local,Full full,double* f,double* K) {
    std::array<double,A> alpha{},fa;
    std::array<double,A*A> Kaa;
    std::array<double,Q*A> Kqa;
    local(alpha.data(),fa.data(),Kaa.data());
    double scale=0.;
    for(double x:fa)scale=std::max(scale,std::abs(x));
    alpha=equilibrate_quadratic<A>(fa,Kaa);
    full(alpha.data(),f,K,fa.data(),Kqa.data(),Kaa.data());
    for(double x:fa)if(!std::isfinite(x)||std::abs(x)>1e-10*(1.+scale))
        throw std::runtime_error("quadratic local equilibrium failed");
    condense_system<Q,A>(f,K,fa.data(),Kqa.data(),Kaa.data());
    return alpha;
}
}
