#pragma once
#include "../../../expression.h"
#include "../../../operations/normalized.h"
#include "../kinematics/metric.h"

namespace unified_shell::complete {
using namespace fem::tensor_expression;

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
}
