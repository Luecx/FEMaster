#pragma once
#include <cmath>
#include "matmul.h"
#include "negate.h"
#include "constant.h"
#include "reciprocal.h"

namespace fem::tensor_expression {

template<class A> struct Sin;
template<class A> struct Cos;

template<class A>
struct Sin : Node<Shape<>, A> {
    static_assert(A::shape::rank == 0);
    static auto eval(const Tensor<Shape<>>& a) {
        return Tensor<Shape<>>{{std::sin(a[0])}};
    }
    template<class V> static constexpr auto diff(V v) {
        return Cos<A>{} * derivative(A{}, v);
    }
};

template<class A>
struct Cos : Node<Shape<>, A> {
    static_assert(A::shape::rank == 0);
    static auto eval(const Tensor<Shape<>>& a) {
        return Tensor<Shape<>>{{std::cos(a[0])}};
    }
    template<class V> static constexpr auto diff(V v) {
        return -Sin<A>{} * derivative(A{}, v);
    }
};

template<class A>
struct Exp : Node<Shape<>, A> {
    static_assert(A::shape::rank == 0);
    static auto eval(const Tensor<Shape<>>& a) {
        return Tensor<Shape<>>{{std::exp(a[0])}};
    }
    template<class V> static constexpr auto diff(V v) {
        return Exp{} * derivative(A{}, v);
    }
};

template<class A>
struct Sqrt : Node<Shape<>, A> {
    static_assert(A::shape::rank == 0);
    static auto eval(const Tensor<Shape<>>& a) {
        return Tensor<Shape<>>{{std::sqrt(a[0])}};
    }
    template<class V> static constexpr auto diff(V v) {
        return (constant<1, 2>() / Sqrt{}) * derivative(A{}, v);
    }
};

template<Expr A> constexpr auto sin(A) { return Sin<A>{}; }
template<Expr A> constexpr auto cos(A) { return Cos<A>{}; }
template<Expr A> constexpr auto exp(A) { return Exp<A>{}; }
template<Expr A> constexpr auto sqrt(A) { return Sqrt<A>{}; }

} // namespace fem::tensor_expression
