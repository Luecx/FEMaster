#pragma once
#include "structural.h"
#include <tuple>
namespace fem::expression {
// Assembly of rectangular blocks; trailing tensor axes are preserved.
template<Index Axis,class A,class B> struct ConcatShape;
template<Index Axis,Index... A,Index... B>
struct ConcatShape<Axis,Shape<A...>,Shape<B...>>{
    static constexpr auto a=Shape<A...>::dims,b=Shape<B...>::dims;
    static_assert(sizeof...(A)==sizeof...(B)&&Axis<sizeof...(A));
    static_assert([]{for(Index i=0;i<a.size();++i)if(i!=Axis&&a[i]!=b[i])return false;return true;}());
    template<Index... I> static auto shape(std::index_sequence<I...>)->Shape<(I==Axis?a[I]+b[I]:a[I])...>;
    using type=decltype(shape(std::make_index_sequence<sizeof...(A)>{}));
};
template<Index Axis,class A,class B> struct Concat : Expression<Concat<Axis,A,B>,typename ConcatShape<Axis,typename A::shape,typename B::shape>::type>{
    using S=typename ConcatShape<Axis,typename A::shape,typename B::shape>::type;
    static constexpr auto lower(detail::Graph& g){
        const auto a=detail::lower<A>(g);const auto b=detail::lower<B>(g);
        constexpr Index inner=[] {Index n=1;for(Index i=Axis+1;i<S::rank;++i)n*=S::dims[i];return n;}();
        constexpr Index an=A::shape::dims[Axis]*inner,bn=B::shape::dims[Axis]*inner;
        std::array<detail::Id,S::size> out{};
        for(Index i=0;i<S::size/(an+bn);++i){
            for(Index j=0;j<an;++j)out[i*(an+bn)+j]=a[i*an+j];
            for(Index j=0;j<bn;++j)out[i*(an+bn)+an+j]=b[i*bn+j];
        }
        return out;
    }
};
template<Index Axis,Expr A> constexpr auto concatenate(A a){return a;}
template<Index Axis,Expr A,Expr B,Expr... C> constexpr auto concatenate(A,B,C... c){
    if constexpr(sizeof...(C)==0)return Concat<Axis,A,B>{};
    else return concatenate<Axis>(Concat<Axis,A,B>{},c...);
}
template<Expr... A> constexpr auto block_row(A... a){return concatenate<1>(a...);}
template<Expr... A> constexpr auto block_matrix(A... a){return concatenate<0>(a...);}
template<class S> struct Zero : Expression<Zero<S>,S>{
    static constexpr auto lower(detail::Graph&){return std::array<detail::Id,S::size>{};}
};
template<class S> constexpr auto zero(){return Zero<S>{};}
// Permute two axes without touching derivative axes.
template<Index I,Index J,class A> struct SwapShape{
    static_assert(I<A::rank&&J<A::rank);
    template<Index... K> static auto shape(std::index_sequence<K...>)->Shape<A::dims[K==I?J:K==J?I:K]...>;
    using type=decltype(shape(std::make_index_sequence<A::rank>{}));
};
template<Index I,Index J,class A> struct SwapAxes : Expression<SwapAxes<I,J,A>,typename SwapShape<I,J,typename A::shape>::type>{
    using S=typename SwapShape<I,J,typename A::shape>::type;
    static constexpr auto lower(detail::Graph& g){
        const auto a=detail::lower<A>(g);std::array<detail::Id,S::size> r{};
        for(Index k=0;k<S::size;++k){
            std::array<Index,S::rank> ix{};Index t=k;
            for(Index d=S::rank;d-->0;){ix[d]=t%S::dims[d];t/=S::dims[d];}
            auto tmp=ix[I];ix[I]=ix[J];ix[J]=tmp;
            Index src=0;for(Index d=0;d<S::rank;++d)src=src*A::shape::dims[d]+ix[d];
            r[k]=a[src];
        }
        return r;
    }
};
template<Index I,Index J,Expr A> constexpr auto swap_axes(A){return SwapAxes<I,J,A>{};}
 // Explicit structural constructions: a symmetric matrix mirrors its upper
 // triangle; diagonal and outer product retain their children as expressions.
template<class A> struct Symmetric : Expression<Symmetric<A>,typename A::shape>{
    static_assert(A::shape::rank==2&&A::shape::dims[0]==A::shape::dims[1]);
    static constexpr auto lower(detail::Graph& g){
        auto a=detail::lower<A>(g);constexpr Index n=A::shape::dims[0];
        for(Index i=0;i<n;++i)for(Index j=0;j<i;++j)a[i*n+j]=a[j*n+i];return a;
    }
};
template<Expr A> constexpr auto symmetric(A){return Symmetric<A>{};}
template<class A> struct Diagonal : Expression<Diagonal<A>,Shape<A::size,A::size>>{
    static_assert(A::shape::rank==1);
    static constexpr auto lower(detail::Graph& g){
        const auto a=detail::lower<A>(g);std::array<detail::Id,A::size*A::size> r{};
        for(Index i=0;i<A::size;++i)r[i*A::size+i]=a[i];return r;
    }
};
template<Expr A> constexpr auto diagonal(A){return Diagonal<A>{};}
template<class A,class B> struct Outer : Expression<Outer<A,B>,Shape<A::size,B::size>>{
    static_assert(A::shape::rank==1&&B::shape::rank==1);
    static constexpr auto lower(detail::Graph& g){
        const auto a=detail::lower<A>(g);const auto b=detail::lower<B>(g);
        std::array<detail::Id,A::size*B::size> out{};
        for(Index i=0;i<A::size;++i)for(Index j=0;j<B::size;++j)out[i*B::size+j]=g.mul(a[i],b[j]);return out;
    }
};
template<Expr A,Expr B> constexpr auto outer(A,B){return Outer<A,B>{};}
template<Index Start,Index Count,class A> struct Slice : Expression<Slice<Start,Count,A>,Shape<Count>>{
    static_assert(Start+Count<=A::size);
    static constexpr auto lower(detail::Graph& g){
        const auto a=detail::lower<A>(g);std::array<detail::Id,Count> out{};
        for(Index i=0;i<Count;++i)out[i]=a[Start+i];return out;
    }
};
template<Index Start,Index Count,Expr A> constexpr auto slice(A){return Slice<Start,Count,A>{};}
}
