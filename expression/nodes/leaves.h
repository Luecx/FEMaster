#pragma once
#include "../core/expression.h"
#include "../compiler/graph.h"
namespace fem::expression {
template<Index I, class S> struct Variable : Expression<Variable<I,S>,S> {
    static_assert(I < detail::Graph::max_variables);
    static constexpr Index id=I;
    static constexpr auto lower(detail::Graph& g) { g.register_variable<S>(I); std::array<detail::Id,S::size> r{}; for(Index i=0;i<S::size;++i) r[i]=g.input(I,i); return r; }
};
template<Index I,class S> constexpr auto variable(){return Variable<I,S>{};}
template<long N,long D=1> struct Constant : Expression<Constant<N,D>,Shape<>> {
    static_assert(D!=0);
    static constexpr auto lower(detail::Graph& g){return std::array{g.constant(double(N)/double(D))};}
};
template<long N,long D=1> constexpr auto constant(){return Constant<N,D>{};}
template<Index N> struct Identity : Expression<Identity<N>,Shape<N,N>> {
    static constexpr auto lower(detail::Graph&){std::array<detail::Id,N*N> r{};for(Index i=0;i<N;++i)r[i*N+i]=1;return r;}
};
template<Index N> constexpr auto identity(){return Identity<N>{};}
}
