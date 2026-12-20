#pragma once
#include "../operations/operations.h"
namespace fem::tensor_expression {
// The local residual and tangent at the supplied internal iterate.
template<Expr W,Expr A>
constexpr auto stationarity(W w,A a) {
    static_assert(W::shape::rank==0);
    auto fa=pullback(w,a,w.graph->constant(1.));
    return outputs(fa,symmetric(jacobian(fa,a)));
}
}
