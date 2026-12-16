#pragma once
#include "algebra.h"
namespace fem::expression {
template<class F,class V> struct Derivative : Expression<Derivative<F,V>,append_shape_t<typename F::shape,typename V::shape>> {
    static constexpr auto lower(detail::Graph& g){auto f=detail::lower<F>(g),v=detail::lower<V>(g);std::array<detail::Id,F::size*V::size> r{};for(Index j=0;j<V::size;++j){detail::DerivativeSweep sweep{g,v[j]};for(Index i=0;i<F::size;++i)r[i*V::size+j]=sweep.diff(f[i]);}return r;}
};
template<Expr F,Index I,class S> constexpr auto derivative(F,Variable<I,S>){return Derivative<F,Variable<I,S>>{};}
template<Expr F,Index I,class S> constexpr auto jacobian(F f,Variable<I,S> v){return reshape<Shape<F::size,S::size>>(derivative(f,v));}
template<class F,class V> struct Hessian : Expression<Hessian<F,V>,Shape<V::size,V::size>> {
    static_assert(F::shape::rank==0);
    static constexpr auto lower(detail::Graph& g){auto f=detail::lower<Derivative<F,V>>(g),v=detail::lower<V>(g);std::array<detail::Id,V::size*V::size> r{};for(Index j=0;j<V::size;++j){detail::DerivativeSweep sweep{g,v[j]};for(Index i=0;i<=j;++i)r[i*V::size+j]=r[j*V::size+i]=sweep.diff(f[i]);}return r;}
};
template<Expr F,Index I,class S> constexpr auto hessian(F,Variable<I,S>){return Hessian<F,Variable<I,S>>{};}
template<class F,class V> struct ReverseHessian : Expression<ReverseHessian<F,V>,Shape<V::size,V::size>> {
    static_assert(F::shape::rank==0);
    static constexpr auto lower(detail::Graph& g){
        const auto v=detail::lower<V>(g);const auto f=detail::lower<F>(g)[0];
        const auto a=detail::reverse_gradient(g,f);
        std::array<detail::Id,V::size*V::size> r{};
        for(Index j=0;j<V::size;++j){
            detail::DerivativeSweep sweep{g,v[j]};
            for(Index i=0;i<=j;++i)r[i*V::size+j]=r[j*V::size+i]=sweep.diff(a[v[i]]);
        }
        return r;
    }
};
template<Expr F,Index I,class S> constexpr auto reverse_hessian(F,Variable<I,S>){return ReverseHessian<F,Variable<I,S>>{};}
 // Reverse sweeps of the forward gradient (reverse-over-forward).
template<class F,class V> struct ForwardReverseHessian : Expression<ForwardReverseHessian<F,V>,Shape<V::size,V::size>> {
    static_assert(F::shape::rank==0);
    static constexpr auto lower(detail::Graph& g){
        const auto v=detail::lower<V>(g);
        const auto f=detail::lower<Derivative<F,V>>(g);
        std::array<detail::Id,V::size*V::size> r{};
        for(Index j=0;j<V::size;++j){
            const auto a=detail::reverse_gradient(g,f[j]);
            for(Index i=0;i<=j;++i)r[i*V::size+j]=r[j*V::size+i]=a[v[i]];
        }
        return r;
    }
};
template<Expr F,Index I,class S> constexpr auto forward_reverse_hessian(F,Variable<I,S>){return ForwardReverseHessian<F,Variable<I,S>>{};}
}
