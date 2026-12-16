#pragma once
#include "structural.h"
namespace fem::expression {
template<class A,class B,bool Vec=(B::shape::rank==1)> struct ProductShape;
template<class A,class B> struct ProductShape<A,B,true>{using type=Shape<A::shape::dims[0]>;};
template<class A,class B> struct ProductShape<A,B,false>{using type=Shape<A::shape::dims[0],B::shape::dims[1]>;};
template<class A,class B> struct MatMul : Expression<MatMul<A,B>,typename ProductShape<A,B>::type> {
    static_assert(A::shape::rank==2 && (B::shape::rank==1||B::shape::rank==2));
    static_assert(A::shape::dims[1]==B::shape::dims[0]);
    using S=typename ProductShape<A,B>::type;
    static constexpr auto lower(detail::Graph& g){auto a=detail::lower<A>(g),b=detail::lower<B>(g);constexpr Index m=A::shape::dims[0],n=A::shape::dims[1],p=B::size/n;std::array<detail::Id,S::size> r{};for(Index i=0;i<m;++i)for(Index j=0;j<p;++j)for(Index k=0;k<n;++k)r[i*p+j]=g.add(r[i*p+j],g.mul(a[i*n+k],b[k*p+j]));return r;}
};
template<Expr A,Expr B> requires(A::shape::rank==2 && (B::shape::rank==1||B::shape::rank==2)) constexpr auto operator*(A,B){return MatMul<A,B>{};}
template<class A,class B> struct Dot : Expression<Dot<A,B>,Shape<>> {
    static_assert(std::same_as<typename A::shape,typename B::shape>);
    static constexpr auto lower(detail::Graph& g){auto a=detail::lower<A>(g),b=detail::lower<B>(g);detail::Id r=0;for(Index i=0;i<A::size;++i)r=g.add(r,g.mul(a[i],b[i]));return std::array{r};}
};
template<Expr A,Expr B> constexpr auto dot(A,B){return Dot<A,B>{};}
namespace detail {
constexpr auto adjugate(Graph& g,const std::array<Id,9>& a){auto minor=[&](Index i,Index j,Index k,Index l){return g.sub(g.mul(a[i],a[j]),g.mul(a[k],a[l]));};return std::array{minor(4,8,5,7),minor(2,7,1,8),minor(1,5,2,4),minor(5,6,3,8),minor(0,8,2,6),minor(2,3,0,5),minor(3,7,4,6),minor(1,6,0,7),minor(0,4,1,3)};}
constexpr Id det(Graph& g,const std::array<Id,9>& a,const std::array<Id,9>& adj){return g.add(g.add(g.mul(a[0],adj[0]),g.mul(a[1],adj[3])),g.mul(a[2],adj[6]));}
}
template<class A> struct Determinant : Expression<Determinant<A>,Shape<>> {
    static_assert(std::same_as<typename A::shape,Shape<3,3>>);
    static constexpr auto lower(detail::Graph& g){auto a=detail::lower<A>(g);return std::array{detail::det(g,a,detail::adjugate(g,a))};}
};
template<Expr A> constexpr auto determinant(A){return Determinant<A>{};}
template<class A> struct Inverse : Expression<Inverse<A>,Shape<3,3>> {
    static_assert(std::same_as<typename A::shape,Shape<3,3>>);
    static constexpr auto lower(detail::Graph& g){auto a=detail::lower<A>(g),r=detail::adjugate(g,a);auto d=detail::det(g,a,r);for(auto& i:r)i=g.div(i,d);return r;}
};
template<Expr A> constexpr auto inverse(A){return Inverse<A>{};}
}
