#pragma once
#include <Eigen/Dense>
#include <array>
namespace fem::expression {
template<int M,int N> using QuadraticForms=std::array<Eigen::Matrix<double,M,M>,N>;
template<int M,int N,int R,class T>
QuadraticForms<M,R> linear_map(const Eigen::MatrixBase<T>& a,const QuadraticForms<M,N>& x){
    QuadraticForms<M,R> out;
    for(int i=0;i<R;++i){
        out[i].setZero();
        for(int j=0;j<N;++j)if(a(i,j)!=0.0)out[i].noalias()+=a(i,j)*x[j];
    }
    return out;
}
}
