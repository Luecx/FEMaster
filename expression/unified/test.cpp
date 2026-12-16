#include "expression.h"
#include <iostream>
#include <algorithm>
namespace ex=fem::tensor_expression;
using namespace ex;
int main(){
    constexpr auto q=variable<0,Shape<2>>();
    constexpr auto a=reshape<Shape<2,1>>(q);
    constexpr auto M=block_matrix(block_row(a*transpose(a),a),block_row(transpose(a),identity<1>()));
    constexpr auto f=dot(M,M);
    constexpr auto J=derivative(M,q);
    constexpr auto g=derivative(f,q);
    constexpr auto H=hessian(f,q);
    static_assert(std::same_as<typename decltype(J)::shape,Shape<3,3,2>>);
    auto k=compile(inputs(q),outputs(M,f,J,g,H));
    Tensor<Shape<2>> x{{0.3,-0.7}};
    k.bind(q,x);k.evaluate();
    const double r=x[0]*x[0]+x[1]*x[1];
    double err=std::abs(k.get(f)[0]-(r+1)*(r+1));
    for(Index i=0;i<2;++i){
        err=std::max(err,std::abs(k.get(g)[i]-4*(r+1)*x[i]));
        for(Index j=0;j<2;++j)err=std::max(err,std::abs(k.get(H)(i,j)-(8*x[i]*x[j]+(i==j?4*(r+1):0))));
    }
    std::cout<<"block matrix nodes="<<decltype(k)::graph_nodes<<" bytes="<<sizeof(k)<<" error="<<err<<"\n";
    if(err>1e-12)return 1;
    // Rotation: norm preservation gives a constant energy and zero derivatives.
    constexpr auto theta=variable<0,Shape<3>>();
    constexpr auto v=stack(constant<1>(),constant<2>(),constant<3>());
    constexpr auto w=rotate(theta,v);
    constexpr auto e=dot(w,w);
    constexpr auto de=derivative(e,theta);
    constexpr auto he=hessian(e,theta);
    auto kr=compile(inputs(theta),outputs(w,e,de,he));
    for(Tensor<Shape<3>> t:{Tensor<Shape<3>>{{0,0,0}},Tensor<Shape<3>>{{0.3,-0.5,0.2}},Tensor<Shape<3>>{{1.1,0.4,-0.7}}}){
        kr.bind(theta,t);kr.evaluate();
        err=std::abs(kr.get(e)[0]-14);
        for(double x:kr.get(de).values)err=std::max(err,std::abs(x));
        for(double x:kr.get(he).values)err=std::max(err,std::abs(x));
        std::cout<<"rotation nodes="<<decltype(kr)::graph_nodes<<" bytes="<<sizeof(kr)<<" error="<<err<<"\n";
        if(err>1e-10)return 2;
    }
    // Mixed matrix and scalar variable, non-square derivative axes.
    constexpr auto A=variable<0,Shape<2,3>>();
    constexpr auto b=variable<1,Shape<3>>();
    constexpr auto y=A*b;
    constexpr auto dy=derivative(y,A);
    constexpr auto mixed=derivative(dy,b);
    static_assert(std::same_as<typename decltype(mixed)::shape,Shape<2,2,3,3>>);
    auto km=compile(inputs(A,b),outputs(y,dy,mixed));
    km.bind(A,Tensor<Shape<2,3>>{{1,2,3,4,5,6}});
    km.bind(b,Tensor<Shape<3>>{{2,3,4}});km.evaluate();
    err=0;
    for(Index i=0;i<2;++i)for(Index j=0;j<2;++j)for(Index l=0;l<3;++l)for(Index m=0;m<3;++m)
        err=std::max(err,std::abs(km.get(mixed)(i,j,l,m)-double(i==j&&l==m)));
    std::cout<<"mixed derivative error="<<err<<"\n";
    if(err>1e-12)return 3;
    std::cout<<"PASS unified tensor expression tests\n";
}
