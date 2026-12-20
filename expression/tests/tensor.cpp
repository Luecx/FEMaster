#include "../expression.h"
#include "solid_kinematics.h"
#include <iostream>
#include <algorithm>
#include <cmath>

using namespace fem::tensor_expression;

int test_tensor() {
    // Block matrix and scalar energy.
    auto k = compile([](Graph& g) {
        auto q = g.variable<2>();
        auto a = reshape<Shape<2,1>>(q);
        auto M = block_matrix(block_row(a*transpose(a),a),block_row(transpose(a),g.identity<1>()));
        auto f = dot(M,M);
        auto J = derivative(M,q);
        static_assert(std::same_as<typename decltype(J)::shape,Shape<3,3,2>>);
        return outputs(M,f,J,derivative(f,q),hessian(f,q));
    });
    Tensor<Shape<2>> x{{0.3,-0.7}};
    k.bind<0>(x); k.evaluate();
    const double r = x[0]*x[0]+x[1]*x[1];
    double err = std::abs(k.get<1>()[0]-(r+1)*(r+1));
    auto gradient = k.get<3>();
    auto H = k.get<4>();
    for (Index i=0;i<2;++i) {
        err=std::max(err,std::abs(gradient[i]-4*(r+1)*x[i]));
        for (Index j=0;j<2;++j)
            err=std::max(err,std::abs(H(i,j)-(8*x[i]*x[j]+(i==j?4*(r+1):0))));
    }
    std::cout<<"block matrix nodes="<<decltype(k)::graph_nodes<<" bytes="<<sizeof(k)<<" error="<<err<<"\n";
    if(err>1e-12)return 1;

    // Rotation norm preservation.
    auto kr=compile([](Graph& g) {
        auto theta=g.variable<3>();
        auto v=stack(g.constant(1),g.constant(2),g.constant(3));
        auto w=rotate(theta,v);
        auto e=dot(w,w);
        return outputs(w,e,derivative(e,theta),hessian(e,theta));
    });
    for (Tensor<Shape<3>> t : {Tensor<Shape<3>>{{0,0,0}},Tensor<Shape<3>>{{0.3,-0.5,0.2}},Tensor<Shape<3>>{{1.1,0.4,-0.7}}}) {
        kr.bind<0>(t);kr.evaluate();
        err=std::abs(kr.get<1>()[0]-14);
        for(double v:kr.get<2>().values)err=std::max(err,std::abs(v));
        for(double v:kr.get<3>().values)err=std::max(err,std::abs(v));
        std::cout<<"rotation nodes="<<decltype(kr)::graph_nodes<<" bytes="<<sizeof(kr)<<" error="<<err<<"\n";
        if(err>1e-10)return 2;
    }

    // Mixed matrix and vector variables, non-square derivative axes.
    auto km=compile([](Graph& g) {
        auto A=g.variable<2,3>(); auto b=g.variable<3>();
        auto y=A*b;
        auto dy=derivative(y,A);
        auto mixed=derivative(dy,b);
        static_assert(std::same_as<typename decltype(mixed)::shape,Shape<2,2,3,3>>);
        return outputs(y,dy,mixed);
    });
    km.bind<0>(Tensor<Shape<2,3>>{{1,2,3,4,5,6}});
    km.bind<1>(Tensor<Shape<3>>{{2,3,4}});km.evaluate();
    err=0; auto mixed=km.get<2>();
    for(Index i=0;i<2;++i)for(Index j=0;j<2;++j)for(Index l=0;l<3;++l)for(Index m=0;m<3;++m)
        err=std::max(err,std::abs(mixed(i,j,l,m)-double(i==j&&l==m)));
    std::cout<<"mixed derivative error="<<err<<"\n";
    if(err>1e-12)return 3;

    // Structural operations preserve derivative axes, with each multi-input
    // stack and block operation represented by a single graph node.
    auto ks=compile([](Graph& g) {
        auto Q=g.variable<2,2>();
        auto tr=transpose(Q);
        auto sl=slice<1,2>(Q);
        auto sy=symmetric(Q);
        auto di=diagonal(sl);
        auto rs=reshape<Shape<4>>(Q);
        return outputs(derivative(tr,Q),derivative(sl,Q),derivative(sy,Q),derivative(di,Q),derivative(rs,Q));
    });
    ks.bind<0>(Tensor<Shape<2,2>>{{1,2,3,4}});ks.evaluate();
    err=0;
    auto dtr=ks.get<0>();auto dsl=ks.get<1>();auto dsy=ks.get<2>();auto ddi=ks.get<3>();auto drs=ks.get<4>();
    for(Index i=0;i<2;++i)for(Index j=0;j<2;++j)for(Index l=0;l<4;++l) {
        err=std::max(err,std::abs(dtr[4*(2*i+j)+l]-double(l==2*j+i)));
        err=std::max(err,std::abs(dsy[4*(2*i+j)+l]-double(l==(i<=j?2*i+j:2*j+i))));
        err=std::max(err,std::abs(ddi[4*(2*i+j)+l]-double(i==j&&l==1+i)));
    }
    for(Index i=0;i<2;++i)for(Index l=0;l<4;++l)err=std::max(err,std::abs(dsl[4*i+l]-double(l==1+i)));
    for(Index i=0;i<4;++i)for(Index l=0;l<4;++l)err=std::max(err,std::abs(drs[4*i+l]-double(i==l)));
    std::cout<<"structural derivative error="<<err<<"\n";
    if(err>1e-12)return 4;

    constexpr bool single_nodes=[] {
        Graph g;
        auto a=g.variable<2,2>();
        auto b=g.variable<2,2>();
        auto row=block_row(a,b,a);
        auto all=block_matrix(row,row,row);
        auto vec=stack(at<0>(a),at<1>(a),at<2>(a));
        auto count=g.data().node_count;
        auto same=block_matrix(row,row,row);
        return all.id==same.id && count==g.data().node_count &&
               g.node(row.id).child_count==3 && g.node(all.id).child_count==3 &&
               g.node(vec.id).child_count==3;
    }();
    static_assert(single_nodes);

    // Primitive inverse and determinant, including derivatives with respect
    // to the matrix itself, not just reference geometry in the brick.
    auto ki=compile([](Graph& g) {
        auto A=g.variable<3,3>();
        auto Ai=inverse(A);
        auto det=determinant(A);
        auto f=dot(Ai,Ai);
        return outputs(A*Ai,det,derivative(det,A),hessian(det,A),
                       f,jacobian(f,A),hessian(f,A));
    });
    Tensor<Shape<3,3>> A{{2.1,0.2,-0.3,0.4,1.7,0.1,-0.2,0.3,2.4}};
    ki.bind<0>(A);ki.evaluate();
    auto I=ki.get<0>();auto dd=ki.get<2>();auto hd=ki.get<3>();
    auto df=ki.get<5>();auto hf=ki.get<6>();
    err=0;
    for(Index i=0;i<3;++i)for(Index j=0;j<3;++j)err=std::max(err,std::abs(I(i,j)-double(i==j)));
    constexpr double h=1e-5;
    for(Index i=0;i<9;++i) {
        auto plus=A,minus=A;plus[i]+=h;minus[i]-=h;
        ki.bind<0>(plus);ki.evaluate();
        auto dp=ki.get<1>()[0],fp=ki.get<4>()[0];auto ddp=ki.get<2>();auto dfp=ki.get<5>();
        ki.bind<0>(minus);ki.evaluate();
        auto dm=ki.get<1>()[0],fm=ki.get<4>()[0];auto ddm=ki.get<2>();auto dfm=ki.get<5>();
        err=std::max(err,std::abs((dp-dm)/(2*h)-dd[i]));
        err=std::max(err,std::abs((fp-fm)/(2*h)-df[i]));
        for(Index j=0;j<9;++j) {
            err=std::max(err,std::abs((ddp[j]-ddm[j])/(2*h)-hd(j,i)));
            err=std::max(err,std::abs((dfp[j]-dfm[j])/(2*h)-hf(j,i)));
        }
    }
    std::cout<<"inverse/determinant derivative error="<<err<<"\n";
    if(err>1e-8)return 5;

    // Scalar variables have no dimensions; scalar chain rules also work with
    // rank-zero differentiation variables.
    auto kf=compile([](Graph& g) {
        auto q=g.variable<>();
        auto f=sin(q)+cos(q)+exp(q)+sqrt(q)+reciprocal(q);
        return outputs(f,derivative(f,q),derivative(derivative(f,q),q));
    });
    const double q=1.3;
    kf.bind<0>(Tensor<Shape<>>{{q}});kf.evaluate();
    err=std::abs(kf.get<1>()[0]-(std::cos(q)-std::sin(q)+std::exp(q)+0.5/std::sqrt(q)-1/(q*q)));
    err=std::max(err,std::abs(kf.get<2>()[0]-(-std::sin(q)-std::cos(q)+std::exp(q)-0.25/(q*std::sqrt(q))+2/(q*q*q))));
    std::cout<<"scalar chain rule error="<<err<<"\n";
    if(err>1e-12)return 6;

    // C3D8: full numerical check of the strain Jacobian and stress Hessian.
    unified_brick::SolidKernel brick;
    constexpr int signs[8][3]={{-1,-1,-1},{1,-1,-1},{1,1,-1},{-1,1,-1},{-1,-1,1},{1,-1,1},{1,1,1},{-1,1,1}};
    Tensor<Shape<8,3>> X{},u{};
    Tensor<Shape<3>> xi{{0.1,-0.2,0.3}};
    Tensor<Shape<6>> S{{1,2,3,4,5,6}};
    for(Index i=0;i<8;++i)for(Index j=0;j<3;++j){
        X(i,j)=signs[i][j];
        u(i,j)=0.03*std::sin(double(3*i+j));
    }
    brick.bind<0>(X);brick.bind<1>(u);brick.bind<2>(xi);brick.bind<3>(S);brick.evaluate();
    auto B=brick.get<1>();auto G=brick.get<2>();
    double errB=0,errG=0;const double detJ=brick.get<3>()[0];
    for(Index i=0;i<24;++i) {
        auto plus=u,minus=u;plus[i]+=h;minus[i]-=h;
        brick.bind<1>(plus);brick.evaluate();auto ep=brick.get<0>();auto bp=brick.get<1>();
        brick.bind<1>(minus);brick.evaluate();auto em=brick.get<0>();auto bm=brick.get<1>();
        for(Index j=0;j<6;++j)errB=std::max(errB,std::abs((ep[j]-em[j])/(2*h)-B(j,i)));
        for(Index j=0;j<24;++j) {
            double d=0;
            for(Index a=0;a<6;++a)d+=S[a]*(bp(a,j)-bm(a,j))/(2*h);
            errG=std::max(errG,std::abs(d-G(j,i)));
        }
    }
    std::cout<<"C3D8 nodes="<<decltype(brick)::graph_nodes<<" raw="<<decltype(brick)::graph_raw_nodes
             <<" bytes="<<sizeof(brick)<<" dense_bytes="<<decltype(brick)::dense_storage_bytes
             <<" recipes="<<decltype(brick)::numerical_recipes<<" terms="<<decltype(brick)::contraction_terms<<" detJ="<<detJ<<" error B="<<errB<<" error G="<<errG<<"\n";
    if(errB>1e-8||errG>1e-8||std::abs(detJ-1)>1e-12)return 7;

    // Compare reverse contractions against the original forward derivatives.
    auto kp=compile([](Graph& g) {
        auto q=g.variable<2,2>();
        auto seed=g.variable<2>();
        auto b=block_row(q,transpose(q));
        auto f=stack(dot(b,b),at<1>(q)*at<2>(q));
        auto scalar=dot(seed,f);
        return outputs(pullback(f,q,seed),derivative(scalar,q),
                       contracted_hessian(f,q,seed),hessian(scalar,q));
    });
    kp.bind<0>(Tensor<Shape<2,2>>{{0.3,-0.6,1.3,0.9}});
    kp.bind<1>(Tensor<Shape<2>>{{0.7,-0.4}});
    kp.evaluate();
    err=0.;
    const auto p0=kp.get<0>(),p1=kp.get<1>();
    const auto p2=kp.get<2>(),p3=kp.get<3>();
    for (Index i=0;i<4;++i) err=std::max(err,std::abs(p0[i]-p1[i]));
    for (Index i=0;i<16;++i) err=std::max(err,std::abs(p2[i]-p3[i]));
    std::cout<<"contracted derivative error="<<err<<"\n";
    if (err>1e-12) return 8;

    std::cout<<"PASS unified tensor expression tests\n";
    return 0;
}
