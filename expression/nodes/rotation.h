#pragma once
#include "algebra.h"
#include <Eigen/Dense>
#include <array>
namespace fem::expression {
// Analytic local primitive R(theta)*v. Rotation provider supplies R, dR,
// d²R (e.g. FEMaster SO(3), including its small-angle treatment).
struct RotatedVector {
    Eigen::Vector3d value;
    Eigen::Matrix3d J;
    std::array<Eigen::Matrix3d,3> H;
    template<class Rotation,class V> RotatedVector(const Rotation& r,const V& v){
        value=r.value*v;
        for(int a=0;a<3;++a)J.col(a)=r.d1[a]*v;
        for(int a=0;a<3;++a)for(int b=0;b<3;++b){
            const Eigen::Vector3d second=r.d2[a][b]*v;
            for(int d=0;d<3;++d)H[d](a,b)=second(d);
        }
    }
};
template<class T,class V> struct Rotate : Expression<Rotate<T,V>,Shape<3>> {
    static_assert(std::same_as<typename T::shape,Shape<3>>&&std::same_as<typename V::shape,Shape<3>>);
    static constexpr auto lower(detail::Graph& g){
        const auto t=detail::lower<T>(g),v=detail::lower<V>(g);
        auto cross=[&](const auto& a,const auto& b){
            return std::array{g.sub(g.mul(a[1],b[2]),g.mul(a[2],b[1])),
                              g.sub(g.mul(a[2],b[0]),g.mul(a[0],b[2])),
                              g.sub(g.mul(a[0],b[1]),g.mul(a[1],b[0]))};
        };
        auto tt=g.add(g.add(g.mul(t[0],t[0]),g.mul(t[1],t[1])),g.mul(t[2],t[2]));
        auto a=g.unary(detail::Op::sinc2,tt),b=g.unary(detail::Op::cosc2,tt);
        auto w=cross(t,v),ww=cross(t,w);
        std::array<detail::Id,3> out{};
        for(Index i=0;i<3;++i)out[i]=g.add(v[i],g.add(g.mul(a,w[i]),g.mul(b,ww[i])));
        return out;
    }
};
template<Expr T,Expr V> constexpr auto rotate(T,V){return Rotate<T,V>{};}
template<class A,class B> struct Cross : Expression<Cross<A,B>,Shape<3>>{
    static_assert(std::same_as<typename A::shape,Shape<3>>&&std::same_as<typename B::shape,Shape<3>>);
    static constexpr auto lower(detail::Graph& g){
        const auto a=detail::lower<A>(g);const auto b=detail::lower<B>(g);
        return std::array{g.sub(g.mul(a[1],b[2]),g.mul(a[2],b[1])),
                          g.sub(g.mul(a[2],b[0]),g.mul(a[0],b[2])),
                          g.sub(g.mul(a[0],b[1]),g.mul(a[1],b[0]))};
    }
};
template<Expr A,Expr B> constexpr auto cross(A,B){return Cross<A,B>{};}
template<detail::Op O,class A> struct RotationScalar : Expression<RotationScalar<O,A>,Shape<>>{
    static_assert(A::shape::rank==0);
    static constexpr auto lower(detail::Graph& g){return std::array{g.unary(O,detail::lower<A>(g)[0])};}
};
template<detail::Op O,Expr A> constexpr auto rotation_scalar_expression(A){return RotationScalar<O,A>{};}
template<Expr T,Expr V> constexpr auto rodrigues(T t,V v){
    const auto tt=dot(t,t);
    const auto a=rotation_scalar_expression<detail::Op::sinc2>(tt);
    const auto b=rotation_scalar_expression<detail::Op::cosc2>(tt);
    const auto w=cross(t,v);
    return v+a*w+b*cross(t,w);
}
} // namespace fem::expression
