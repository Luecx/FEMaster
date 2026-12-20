#pragma once
#include "linear_solve.h"
namespace fem::tensor_expression {
// Reduce a Newton system derived from a scalar potential at any local
// iterate, with K_aq=transpose(K_qa). f and K are updated in place.
template<Index Q,Index A>
void condense_system(double* f,double* K,const double* fa,const double* Kqa,const double* Kaa) {
    std::array<double,A*A> D;
    std::array<double,A*(Q+1)> rhs;
    std::copy_n(Kaa,A*A,D.data());
    for(Index a=0;a<A;++a) {
        rhs[a*(Q+1)]=fa[a];
        for(Index j=0;j<Q;++j)rhs[a*(Q+1)+j+1]=Kqa[j*A+a];
    }
    auto x=linear_solve<A,Q+1>(D,rhs);
    for(Index i=0;i<Q;++i) {
        for(Index a=0;a<A;++a)f[i]-=Kqa[i*A+a]*x[a*(Q+1)];
        for(Index j=i;j<Q;++j) {
            for(Index a=0;a<A;++a)K[i*Q+j]-=Kqa[i*A+a]*x[a*(Q+1)+j+1];
            K[j*Q+i]=K[i*Q+j];
        }
    }
}
}
