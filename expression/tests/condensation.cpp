#include "../expression.h"
#include <iostream>
using namespace fem::tensor_expression;
int test_condensation() {
    // W = 1/2 (q+a)^2 + a^2, so a=-q/3, f=2q/3, K=2/3.
    auto local=compile([](Graph& g) {
        auto q=g.variable<1>(),a=g.internal<1>();
        auto W=0.5*dot(q+a,q+a)+dot(a,a);
        return stationarity(W,a);
    });
    auto full=compile([](Graph& g) {
        auto q=g.variable<1>(),a=g.internal<1>();
        auto W=0.5*dot(q+a,q+a)+dot(a,a);
        return condense(W,q,a);
    });
    local.bind<0>(Tensor<Shape<1>>{{3.}});
    full.bind<0>(Tensor<Shape<1>>{{3.}});
    double f,K;
    auto a=evaluate_condensed_quadratic<1,1>(
        [&](const double* alpha,double* fa,double* Kaa) {
            local.bind<1>(Tensor<Shape<1>>{{alpha[0]}});local.evaluate();
            *fa=local.get<0>()[0];*Kaa=local.get<1>()[0];
        },
        [&](const double* alpha,double* f,double* K,double* fa,double* Kqa,double* Kaa) {
            full.bind<1>(Tensor<Shape<1>>{{alpha[0]}});full.evaluate();
            *f=full.get<1>()[0];*K=full.get<2>()[0];
            *fa=full.get<3>()[0];*Kqa=full.get<4>()[0];*Kaa=full.get<5>()[0];
        },&f,&K);
    if(std::abs(a[0]+1.)>1e-12||std::abs(f-2.)>1e-12||std::abs(K-2./3)>1e-12)return 1;
    // Pivoting permits an invertible indefinite local tangent; a singular
    // tangent must fail instead of silently producing invalid results.
    auto x=linear_solve<2,1>({0.,1.,1.,0.},{2.,3.});
    if(x[0]!=3.||x[1]!=2.)return 2;
    bool singular=false;
    try{(void)linear_solve<2,1>({1.,1.,1.,1.},{1.,1.});}
    catch(const std::runtime_error&){singular=true;}
    if(!singular)return 3;
    std::cout<<"PASS generic quadratic condensation, pivoting, singularity detection\n";
    return 0;
}
