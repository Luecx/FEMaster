#pragma once
#include "leaves.h"

namespace fem::expression {

template<class A, class B>
using ElementwiseShape = std::conditional_t<A::shape::rank == 0,
                                              typename B::shape, typename A::shape>;

// A shared implementation; each public operation is a distinct expression class.
template<class Derived, class A, class B, detail::Op O>
struct Elementwise : Expression<Derived, ElementwiseShape<A, B>> {
    static_assert(std::same_as<typename A::shape, typename B::shape> ||
                  A::shape::rank == 0 || B::shape::rank == 0);
    using S = ElementwiseShape<A, B>;

    static constexpr auto lower(detail::Graph& g) {
        auto a = detail::lower<A>(g);
        auto b = detail::lower<B>(g);
        std::array<detail::Id, S::size> r{};
        for (Index i = 0; i < S::size; ++i)
            r[i] = g.binary(O, a[A::shape::rank == 0 ? 0 : i],
                               b[B::shape::rank == 0 ? 0 : i]);
        return r;
    }
};

template<class A, class B> struct Add : Elementwise<Add<A,B>, A,B,detail::Op::add> {};
template<class A, class B> struct Subtract : Elementwise<Subtract<A,B>, A,B,detail::Op::sub> {};
template<class A, class B> struct Multiply : Elementwise<Multiply<A,B>, A,B,detail::Op::mul> {};
template<class A, class B> struct Divide : Elementwise<Divide<A,B>, A,B,detail::Op::div> {};

template<Expr A, Expr B> constexpr auto operator+(A, B) { return Add<A,B>{}; }
template<Expr A, Expr B> constexpr auto operator-(A, B) { return Subtract<A,B>{}; }
template<Expr A, Expr B> constexpr auto hadamard(A, B) { return Multiply<A,B>{}; }
template<Expr A, Expr B> constexpr auto operator/(A, B) { return Divide<A,B>{}; }
template<Expr A, Expr B> requires(A::shape::rank == 0 || B::shape::rank == 0)
constexpr auto operator*(A, B) { return Multiply<A,B>{}; }

} // namespace fem::expression
