#pragma once
#include "../graph/model/graph.h"
#include "add.h"
#include "negate.h"
#include "hadamard.h"
#include "matmul.h"

namespace fem::tensor_expression {

template<Expr A, Expr B>
constexpr auto operator*(A a, B b) {
    if constexpr (A::shape::rank == 0 || B::shape::rank == 0) return hadamard(a,b);
    else return matmul(a,b);
}

template<Expr A> constexpr auto operator*(double a, A b) { return b.graph->constant(a)*b; }
template<Expr A> constexpr auto operator*(A a, double b) { return a*a.graph->constant(b); }
template<Expr A> constexpr auto operator+(double a, A b) { return b.graph->template constant<typename A::shape>(a)+b; }
template<Expr A> constexpr auto operator+(A a, double b) { return b+a; }
template<Expr A> constexpr auto operator-(A a, double b) { return a+(-b); }
template<Expr A> constexpr auto operator-(double a, A b) { return a+(-b); }

} // namespace fem::tensor_expression
