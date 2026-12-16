#pragma once
#include "arithmetic.h"
namespace fem::expression {
template<class A,Index I> struct Component : Expression<Component<A,I>,Shape<>> {
    static_assert(I<A::size);
    static constexpr auto lower(detail::Graph& g){return std::array{detail::lower<A>(g)[I]};}
};
template<Index I,Expr A> constexpr auto at(A){return Component<A,I>{};}
template<class A,class S> struct Reshape : Expression<Reshape<A,S>,S> {
    static_assert(A::size==S::size);
    static constexpr auto lower(detail::Graph& g){return detail::lower<A>(g);}
};
template<class S,Expr A> constexpr auto reshape(A){return Reshape<A,S>{};}
template<class A> struct Transpose : Expression<Transpose<A>,Shape<A::shape::dims[1],A::shape::dims[0]>> {
    static_assert(A::shape::rank==2);
    static constexpr auto lower(detail::Graph& g){auto a=detail::lower<A>(g);std::array<detail::Id,A::size> r{};constexpr Index m=A::shape::dims[0],n=A::shape::dims[1];for(Index i=0;i<m;++i)for(Index j=0;j<n;++j)r[j*m+i]=a[i*n+j];return r;}
};
template<Expr A> constexpr auto transpose(A){return Transpose<A>{};}
template<class... A> struct Stack : Expression<Stack<A...>,Shape<sizeof...(A)>> {
    static_assert(((A::shape::rank==0)&&...));
    static constexpr auto lower(detail::Graph& g){return std::array{detail::lower<A>(g)[0]...};}
};
template<Expr... A> constexpr auto stack(A...){return Stack<A...>{};}
}
