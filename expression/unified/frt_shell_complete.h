#pragma once
#include "frt_shell_potential.h"

namespace unified_shell::complete {
using namespace fem::tensor_expression;

template<Index I, Expr A>
constexpr auto row(A a) {
    return slice<I*A::shape::dims[1],A::shape::dims[1]>(a);
}
template<Index I,Index N,Expr A>
constexpr auto sample(A a) {
    return reshape<Shape<N,N>>(slice<I*N*N,N*N>(a));
}
template<Expr A> constexpr auto normalized(A a) { return a/sqrt(dot(a,a)); }

// Four-node bilinear shape functions and their parametric derivatives.
inline constexpr auto shape_kernel=[](Graph& g) {
    auto r=g.variable<>(),s=g.variable<>();
    return outputs(
        0.25*stack((1-r)*(1-s),(1+r)*(1-s),(1+r)*(1+s),(1-r)*(1+s)),
        0.25*stack(-(1-s),(1-s),(1+s),-(1+s)),
        0.25*stack(-(1-r),-(1+r),(1+r),(1-r)));
};

// Reference geometry is independent of the current displacement.
inline constexpr auto reference_point=[](Graph& g) {
    auto X=g.variable<4,3>(),D=g.variable<4,3>();
    auto n=g.variable<4>(),nr=g.variable<4>(),ns=g.variable<4>();
    auto xr=transpose(X)*nr, xs=transpose(X)*ns;
    auto normal=cross(xr,xs);
    auto w=sqrt(dot(normal,normal));
    auto ez=normal/w;
    auto ey=normalized(cross(ez,normalized(xr)));
    auto ex=normalized(cross(ey,ez));
    auto basis=transpose(stack(ex,ey,ez));

    auto j00=dot(xr,ex),j01=dot(xr,ey);
    auto j10=dot(xs,ex),j11=dot(xs,ey);
    auto det=j00*j11-j01*j10;
    auto a=j11/det,b=-j01/det,d=-j10/det,e=j00/det;
    auto J=stack(stack(j00,j01),stack(j10,j11));
    auto V=stack(stack(a,b),stack(d,e));
    auto na=a*nr+b*ns,nb=d*nr+e*ns;
    auto P=stack(stack(a*a,b*b,a*b),stack(d*d,e*e,d*e),
                 stack(2*a*d,2*b*e,a*e+b*d));
    auto z33=g.constant<Shape<3,3>>(0); auto z32=g.constant<Shape<3,2>>(0);
    auto z23=g.constant<Shape<2,3>>(0);
    auto local=block_matrix(block_row(P,z33,z32),
                            block_row(z33,P,z32),
                            block_row(z23,z23,V));
    auto Dlocal=transpose(basis)*(transpose(D)*n);
    auto dx=at<0>(Dlocal),dy=at<1>(Dlocal),dz=at<2>(Dlocal),zero=g.constant(0.);
    auto coupling=stack(stack(2*dx,zero,dy),stack(zero,2*dy,dx));
    auto deskew=block_matrix(block_row(g.identity<6>(),g.constant<Shape<6,2>>(0)),
        block_row(-(J*coupling*P)/dz,z23,g.identity<2>()/dz));
    return outputs(na,nb,basis,local,deskew,metric(concatenate<0>(X,D),nr,ns,n),w);
};

inline constexpr auto reference_director=[](Graph& g) {
    auto X=g.variable<4,3>();
    auto nr=g.variable<4>(),ns=g.variable<4>();
    return outputs(normalized(cross(transpose(X)*nr,transpose(X)*ns)));
};

template<Index I,Expr Q,Expr X>
constexpr auto position(Q q,X x) { return row<I>(x)+slice<6*I,3>(q); }
template<Index I,Expr Q>
constexpr auto rotation(Q q) {
    auto theta=slice<6*I+3,3>(q);
    auto I3=q.graph->template identity<3>();
    return transpose(stack(rotate(theta,row<0>(I3)),
                           rotate(theta,row<1>(I3)),
                           rotate(theta,row<2>(I3))));
}

template<Index I,Expr Y,Expr N,Expr E0>
constexpr auto raw(Y y,N n,N nr,N ns,E0 ref) {
    return metric(y,row<I>(nr),row<I>(ns),row<I>(n))-row<I>(ref);
}

template<Index I,Index Component,Expr Y,Expr N,Expr E0,Expr M>
constexpr auto tying(Y y,N n,N nr,N ns,E0 ref,M deskew) {
    // Only the corresponding shear component is sampled. The reference
    // deskew map has a membrane coupling and one diagonal shear coefficient.
    auto e=raw<I>(y,n,nr,ns,ref);
    auto L=sample<I,8>(deskew);
    return dot(slice<8*Component,3>(L),slice<0,3>(e))
         + at<9*Component>(L)*at<Component>(e);
}
template<Index I,Expr M,Expr E,Expr S>
constexpr auto local_strain(M local,E e,S shear) {
    // The local reference map has two identical 3x3 blocks and a 2x2
    // shear block; preserve structural zeros and repeated coefficients.
    auto L=sample<I,8>(local);
    auto P=stack(slice<0,3>(L),slice<8,3>(L),slice<16,3>(L));
    auto V=stack(slice<54,2>(L),slice<62,2>(L));
    return concatenate<0>(P*slice<0,3>(e),P*slice<3,3>(e),V*shear);
}

// Sample-dependent quantities are fixed at reference setup. The graph below
// contains the full current element, four tying points and four Gauss points.
inline constexpr auto element=[](Graph& g) {
    auto X=g.variable<4,3>(),D=g.variable<4,3>();
    auto q=g.variable<24>();
    auto C=symmetric(g.variable<8,8>());
    auto n=g.variable<8,4>(),nr=g.variable<8,4>(),ns=g.variable<8,4>();
    auto na=g.variable<4,4>(),nb=g.variable<4,4>();
    auto basis=g.variable<4,3,3>();
    auto local=g.variable<4,8,8>(); auto deskew=g.variable<8,8,8>();
    auto ref=g.variable<8,8>();
    auto weights=g.variable<4>();

    auto x=stack(position<0>(q,X),position<1>(q,X),position<2>(q,X),position<3>(q,X));
    auto R0=rotation<0>(q),R1=rotation<1>(q),R2=rotation<2>(q),R3=rotation<3>(q);
    auto rotated=[&](auto v0,auto v1,auto v2,auto v3) {
        return stack(R0*v0,R1*v1,R2*v2,R3*v3);
    };
    auto y=concatenate<0>(x,rotated(row<0>(D),row<1>(D),row<2>(D),row<3>(D)));

    auto t0=tying<4,6>(y,n,nr,ns,ref,deskew);
    auto t1=tying<5,6>(y,n,nr,ns,ref,deskew);
    auto t2=tying<6,7>(y,n,nr,ns,ref,deskew);
    auto t3=tying<7,7>(y,n,nr,ns,ref,deskew);

    auto strain=[&]<Index I>() {
        constexpr double a=0.5773502691896257645;
        constexpr double r=(I==0||I==3)?-a:a,s=(I<2)?-a:a;
        auto e=raw<I>(y,n,nr,ns,ref);
        auto shear=stack(0.5*((1-s)*t0+(1+s)*t1),0.5*((1-r)*t2+(1+r)*t3));
        return local_strain<I>(local,e,shear);
    };
    auto drill=[&]<Index I>() {
        auto frame=transpose(sample<I,3>(basis));
        auto a=row<0>(frame),b=row<1>(frame);
        auto ya=rotated(a,a,a,a),yb=rotated(b,b,b,b);
        return gamma(concatenate<0>(x,ya,yb),row<I>(na),row<I>(nb),row<I>(n));
    };
    auto E0=strain.template operator()<0>(),E1=strain.template operator()<1>();
    auto E2=strain.template operator()<2>(),E3=strain.template operator()<3>();
    auto d0=drill.template operator()<0>(),d1=drill.template operator()<1>();
    auto d2=drill.template operator()<2>(),d3=drill.template operator()<3>();
    auto density=[&](auto E,auto v) {
        // Positive elastic C(2,2), as in the SPD benchmark.
        return 0.5*dot(E,C*E)+0.5e-5*at<18>(C)*v*v;
    };
    auto W=at<0>(weights)*density(E0,d0)+at<1>(weights)*density(E1,d1)
          +at<2>(weights)*density(E2,d2)+at<3>(weights)*density(E3,d3);
    auto f=pullback(W,q,g.constant(1.));
    auto K=symmetric(jacobian(f,q));
    return outputs(stack(E0,E1,E2,E3),jacobian(stack(E0,E1,E2,E3),q),W,f,K);
};

} // namespace unified_shell::complete
