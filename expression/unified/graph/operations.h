#pragma once
#include "graph.h"
#include "pullback.h"
#include <concepts>

namespace fem::tensor_expression {

template<Dimensions D, Index... I>
auto shape_from(std::index_sequence<I...>) -> Shape<D.dims[I]...>;

template<Dimensions D>
using ShapeOf = decltype(shape_from<D>(std::make_index_sequence<D.rank>{}));

template<Expr A, Expr... B>
constexpr Graph& common_graph(A a, B... b) {
    if (!((a.graph == b.graph) && ...)) throw std::logic_error("expressions belong to different graphs");
    return *a.graph;
}

template<Expr A, Expr B>
constexpr auto operator+(A a, B b) {
    static_assert(std::same_as<typename A::shape,typename B::shape>);
    auto& g = common_graph(a,b);
    return Expression<typename A::shape>{&g,g.add(a.id,b.id)};
}

template<Expr A>
constexpr auto operator-(A a) {
    return Expression<typename A::shape>{a.graph,a.graph->negate(a.id)};
}

template<Expr A, Expr B>
constexpr auto operator-(A a, B b) { return a + (-b); }

template<Operation Op, Expr A, Expr B>
constexpr auto product(A a, B b) {
    constexpr auto shape = bilinear_shape(Op,dimensions<typename A::shape>(),dimensions<typename B::shape>());
    auto& g = common_graph(a,b);
    return Expression<ShapeOf<shape>>{&g,g.bilinear(Op,a.id,b.id)};
}

template<Expr A, Expr B> constexpr auto hadamard(A a, B b) { return product<Operation::hadamard>(a,b); }
template<Expr A, Expr B> constexpr auto matmul(A a, B b) { return product<Operation::matmul>(a,b); }
template<Expr A, Expr B> constexpr auto dot(A a, B b) { return product<Operation::dot>(a,b); }
template<Expr A, Expr B> constexpr auto outer(A a, B b) { return product<Operation::outer>(a,b); }
template<Expr A, Expr B> constexpr auto cross(A a, B b) { return product<Operation::cross>(a,b); }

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

template<Operation Op, Expr A>
constexpr auto scalar_function(A a, Index order = 0) {
    static_assert(A::shape::rank == 0);
    return Expression<Shape<>>{a.graph,a.graph->unary(Op,a.id,{},order)};
}
template<Expr A> constexpr auto reciprocal(A a) { return scalar_function<Operation::reciprocal>(a); }
template<Expr A, Expr B> constexpr auto operator/(A a, B b) { return a*reciprocal(b); }
template<Expr A> constexpr auto operator/(A a, double b) { return a*(1.0/b); }
template<Expr A> constexpr auto sin(A a) { return scalar_function<Operation::sin>(a); }
template<Expr A> constexpr auto cos(A a) { return scalar_function<Operation::cos>(a); }
template<Expr A> constexpr auto exp(A a) { return scalar_function<Operation::exp>(a); }
template<Expr A> constexpr auto sqrt(A a) { return scalar_function<Operation::sqrt>(a); }

template<class S, Expr A>
constexpr auto reshape(A a) {
    static_assert(S::size == A::size);
    return Expression<S>{a.graph,a.graph->reshape(a.id,dimensions<S>())};
}

template<Index Start, Index Count, Expr A>
constexpr auto slice(A a) {
    static_assert(Start+Count <= A::size);
    using S = Shape<Count>;
    return Expression<S>{a.graph,a.graph->slice(a.id,dimensions<S>(),Start)};
}

template<Index I, Expr A>
constexpr auto at(A a) {
    static_assert(I < A::size);
    return Expression<Shape<>>{a.graph,a.graph->slice(a.id,{},I)};
}

template<Index First, Index Second, Expr A>
constexpr auto swap_axes(A a) {
    static_assert(First < A::shape::rank && Second < A::shape::rank);
    constexpr auto shape = [] {
        auto s = dimensions<typename A::shape>();
        std::swap(s.dims[First],s.dims[Second]);
        return s;
    }();
    return Expression<ShapeOf<shape>>{a.graph,a.graph->structural(Operation::swap_axes,a.id,shape,First,Second)};
}

template<Expr A>
constexpr auto transpose(A a) {
    static_assert(A::shape::rank == 2);
    return swap_axes<0,1>(a);
}

template<Expr A>
constexpr auto diagonal(A a) {
    static_assert(A::shape::rank == 1);
    using S = Shape<A::size,A::size>;
    return Expression<S>{a.graph,a.graph->structural(Operation::diagonal,a.id,dimensions<S>(),A::size)};
}

template<Expr A>
constexpr auto symmetric(A a) {
    using S = typename A::shape;
    static_assert(S::rank == 2 && S::dims[0] == S::dims[1]);
    return Expression<S>{a.graph,a.graph->structural(Operation::symmetric,a.id,dimensions<S>(),S::dims[0])};
}

template<Index Axis, Expr A, Expr... B>
constexpr auto concatenate(A a, B... b) {
    constexpr auto shape = [] {
        auto s = dimensions<typename A::shape>();
        static_assert(Axis < A::shape::rank);
        const auto append_shape = [&](Dimensions t) {
            if (t.rank != s.rank) throw std::logic_error("concat rank mismatch");
            for (Index i = 0; i < s.rank; ++i)
                if (i != Axis && s.dims[i] != t.dims[i]) throw std::logic_error("concat shape mismatch");
            s.dims[Axis] += t.dims[Axis];
        };
        (append_shape(dimensions<typename B::shape>()), ...);
        return s;
    }();
    auto& g = common_graph(a,b...);
    const std::array<NodeId,1+sizeof...(B)> ids{a.id,b.id...};
    return Expression<ShapeOf<shape>>{&g,g.join(Operation::concatenate,ids.data(),ids.size(),Axis)};
}

template<Expr... A> constexpr auto block_row(A... a) { return concatenate<1>(a...); }
template<Expr... A> constexpr auto block_matrix(A... a) { return concatenate<0>(a...); }

template<Expr A, Expr... B>
constexpr auto stack(A a, B... b) {
    static_assert((std::same_as<typename A::shape,typename B::shape> && ...));
    using S = append_shape<Shape<1+sizeof...(B)>,typename A::shape>;
    auto& g = common_graph(a,b...);
    const std::array<NodeId,1+sizeof...(B)> ids{a.id,b.id...};
    return Expression<S>{&g,g.join(Operation::stack,ids.data(),ids.size())};
}

// The primitive matrix operations each produce a single graph node.
template<Expr A>
constexpr auto inverse(A a) {
    static_assert(std::same_as<typename A::shape,Shape<3,3>>);
    return Expression<Shape<3,3>>{a.graph,a.graph->unary(Operation::inverse,a.id,dimensions<Shape<3,3>>())};
}

template<Expr A>
constexpr auto determinant(A a) {
    static_assert(std::same_as<typename A::shape,Shape<3,3>>);
    return Expression<Shape<>>{a.graph,a.graph->unary(Operation::determinant,a.id,{})};
}

template<Expr F, Expr V>
constexpr auto derivative(F f, V v) {
    auto& g = common_graph(f,v);
    using S = append_shape<typename F::shape,typename V::shape>;
    return Expression<S>{&g,g.differentiate(f.id,v.id)};
}

template<Expr F, Expr V, Expr S>
constexpr auto pullback(F f,V v,S seed) {
    static_assert(std::same_as<typename F::shape,typename S::shape>);
    auto& g=common_graph(f,v,seed);
    return Expression<typename V::shape>{&g,pullback_id(g,f.id,v.id,seed.id)};
}

// Hessian of <seed, f(v)> with seed treated as a fixed input. Differentiate
// the already contracted gradient, not the full component Hessian of f.
template<Expr F, Expr V, Expr S>
constexpr auto contracted_hessian(F f,V v,S seed) {
    auto& g=common_graph(f,v,seed);
    if (g.node(seed.id).dependencies & g.node(v.id).dependencies)
        throw std::logic_error("contracted Hessian requires an independent seed");
    return symmetric(reshape<Shape<V::size,V::size>>(derivative(pullback(f,v,seed),v)));
}

template<Expr F, Expr V>
constexpr auto jacobian(F f, V v) { return reshape<Shape<F::size,V::size>>(derivative(f,v)); }

template<Expr F, Expr V>
constexpr auto hessian(F f, V v) {
    static_assert(F::shape::rank == 0);
    return symmetric(reshape<Shape<V::size,V::size>>(derivative(derivative(f,v),v)));
}

template<Expr T, Expr V>
constexpr auto rotate(T theta, V vector) {
    auto tt = dot(theta,theta);
    auto a = scalar_function<Operation::sinc2>(tt);
    auto b = scalar_function<Operation::cosc2>(tt);
    auto w = cross(theta,vector);
    return vector + a*w + b*cross(theta,w);
}

template<Expr A, Expr... B>
constexpr auto outputs(A a, B... b) {
    common_graph(a,b...);
    return std::array<NodeId,1+sizeof...(B)>{a.id,b.id...};
}

} // namespace fem::tensor_expression
