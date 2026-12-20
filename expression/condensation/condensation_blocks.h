#pragma once
#include "../operations/operations.h"
namespace fem::tensor_expression {
// Symbolic outputs for a symmetric, twice differentiable scalar potential.
// The internal variable is held fixed during partial differentiation.
template<Expr W,Expr Q,Expr A,Expr... Extra>
constexpr auto condense(W w,Q q,A a,Extra... extra) {
    static_assert(W::shape::rank==0);
    auto one=w.graph->constant(1.);
    auto fq=pullback(w,q,one);
    auto fa=pullback(w,a,one);
    auto Kqq=symmetric(jacobian(fq,q));
    auto Kqa=jacobian(fa,q); // a,q axes; transpose gives q,a
    auto Kaa=symmetric(jacobian(fa,a));
    return outputs(extra...,w,fq,Kqq,fa,transpose(Kqa),Kaa);
}
}
