#pragma once
#include "../../../expression.h"
#include "../kinematics/position.h"
#include "../kinematics/rotation.h"
#include "../mitc/tying.h"
#include "../mitc/local_strain.h"
#include "../drilling/gamma.h"
#include "../eas/membrane_enhancement.h"

namespace unified_shell::complete {
using namespace fem::tensor_expression;

// Sample-dependent quantities are fixed at reference setup. The graph below
// contains the full current element, four tying points and four Gauss points.
template<bool Enhanced=false,bool LocalOnly=false>
constexpr auto element_graph(Graph& g) {
    auto X=g.variable<4,3>(),D=g.variable<4,3>();
    auto q=g.variable<24>();
    auto C=symmetric(g.variable<8,8>());
    auto n=g.variable<8,4>(),nr=g.variable<8,4>(),ns=g.variable<8,4>();
    auto na=g.variable<4,4>(),nb=g.variable<4,4>();
    auto basis=g.variable<4,3,3>();
    auto local=g.variable<4,8,8>(); auto deskew=g.variable<8,8,8>();
    auto ref=g.variable<8,8>();
    auto weights=g.variable<4>();
    // Additional inputs are present only for the EAS formulation.
    auto alpha=[&] {
        if constexpr(Enhanced)return g.internal<4>();
        else return g.constant<Shape<4>>(0);
    }();
    auto center=[&] {
        if constexpr(Enhanced)return g.variable<3,3>();
        else return g.constant<Shape<3,3>>(0);
    }();
    auto center_weight=[&] {
        if constexpr(Enhanced)return g.variable<>();
        else return g.constant(0.);
    }();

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
        auto E=local_strain<I>(local,e,shear);
        if constexpr(Enhanced) {
            return E+membrane_enhancement(r,s,alpha,center,center_weight,at<I>(weights));
        } else return E;
    };
    auto drill=[&]<Index I>() {
        auto frame=transpose(sample<I,3>(basis));
        auto a=row<0>(frame),b=row<1>(frame);
        auto ya=rotated(a,a,a,a),yb=rotated(b,b,b,b);
        return gamma(concatenate<0>(x,ya,yb),row<I>(na),row<I>(nb),row<I>(n));
    };
    auto strains=map<4>(strain);
    auto drilling=map<4>(drill);
    auto W=integrate(weights,[&]<Index I>() {
        auto E=row<I>(strains);
        auto v=at<I>(drilling);
        return 0.5*dot(E,C*E)+0.5e-5*coefficient<2,2>(C)*v*v;
    });
    if constexpr(LocalOnly) {
        static_assert(Enhanced);
        return stationarity(W,alpha);
    } else if constexpr(Enhanced) {
        return condense(W,q,alpha,strains,jacobian(strains,q));
    } else {
        auto f=pullback(W,q,g.constant(1.));
        auto K=symmetric(jacobian(f,q));
        return outputs(strains,jacobian(strains,q),W,f,K);
    }
}
}
