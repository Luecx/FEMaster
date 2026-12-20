#pragma once
#include "../core/shape.h"
#include <array>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace fem::tensor_expression {
// Small dense solve with partial pivoting, shared by local equilibrium and
// condensation. A and RHS are row-major; multiple columns share one factorization.
template<Index N,Index R>
auto linear_solve(std::array<double,N*N> A,std::array<double,N*R> B) {
    double scale=0.;
    for(double a:A) {
        if(!std::isfinite(a))throw std::runtime_error("nonfinite local tangent");
        scale=std::max(scale,std::abs(a));
    }
    for(double b:B)if(!std::isfinite(b))throw std::runtime_error("nonfinite local residual");
    for(Index k=0;k<N;++k) {
        Index pivot=k;
        for(Index i=k+1;i<N;++i)if(std::abs(A[i*N+k])>std::abs(A[pivot*N+k]))pivot=i;
        if(std::abs(A[pivot*N+k])<=std::numeric_limits<double>::epsilon()*N*scale)
            throw std::runtime_error("singular local tangent");
        for(Index j=0;j<N;++j)std::swap(A[k*N+j],A[pivot*N+j]);
        for(Index j=0;j<R;++j)std::swap(B[k*R+j],B[pivot*R+j]);
        for(Index i=k+1;i<N;++i) {
            double factor=A[i*N+k]/A[k*N+k];
            for(Index j=k+1;j<N;++j)A[i*N+j]-=factor*A[k*N+j];
            for(Index j=0;j<R;++j)B[i*R+j]-=factor*B[k*R+j];
        }
    }
    for(Index i=N;i-- >0;)for(Index j=0;j<R;++j) {
        for(Index k=i+1;k<N;++k)B[i*R+j]-=A[i*N+k]*B[k*R+j];
        B[i*R+j]/=A[i*N+i];
        if(!std::isfinite(B[i*R+j]))throw std::runtime_error("nonfinite local solution");
    }
    return B;
}
}
