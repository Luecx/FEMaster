#pragma once
#include <Eigen/Dense>
#include <array>
namespace fem::expression {
// Map from Q scalar DOFs to M independent D-component vector blocks.
// Each block depends on one contiguous D-component input block. Multiple
// outputs may share an input block. Nonlinear local derivatives supplied by
// the primitive; the full first and second chain rules live here.
template<int M,int Q,int D=3> struct BlockPullback {
    using Vector=Eigen::Matrix<double,D,1>;
    using Matrix=Eigen::Matrix<double,D,D>;
    using Values=Eigen::Matrix<double,M,D,Eigen::RowMajor>;
    using Hessian=Eigen::Matrix<double,M,M>;
    using Gradient=Eigen::Matrix<double,Q,1>;
    using Tangent=Eigen::Matrix<double,Q,Q>;
    struct Block {
        int base;
        bool affine;
        Matrix J;
        std::array<Matrix,D> H;
    };
    Values y;
    std::array<Block,M> blocks;
    void identity(int i,int base,const Vector& v){
        y.row(i)=v.transpose();
        auto& b=blocks[i];b.base=base;b.affine=true;b.J.setIdentity();
    }
    template<class Primitive> void nonlinear(int i,int base,const Primitive& p){
        y.row(i)=p.value.transpose();
        auto& b=blocks[i];b.base=base;b.affine=false;b.J=p.J;b.H=p.H;
    }
    Gradient gradient(const Values& g)const{
        Gradient result=Gradient::Zero();
        for(int i=0;i<M;++i){
            const auto& b=blocks[i];
            if(b.affine)result.template segment<D>(b.base)+=g.row(i).transpose();
            else result.template segment<D>(b.base).noalias()+=b.J.transpose()*g.row(i).transpose();
        }
        return result;
    }
    // H is symmetric by construction (Hessian of a scalar function).
    // Visit one triangle in the small Cartesian coefficient matrix.
    // Repeated input blocks are allowed: both contributions are accumulated
    // even when the two output blocks map to the same DOF block.
    void add_symmetric_hessian(const Hessian& H,const Values& g,Tangent& k,double scale=1.0)const{
        for(int i=0;i<M;++i){
            const auto& a=blocks[i];
            for(int j=i;j<M;++j){
                const double w=scale*H(i,j);if(w==0.0)continue;
                const auto& b=blocks[j];
                if(a.affine&&b.affine){
                    k.template block<D,D>(a.base,b.base).diagonal().array()+=w;
                    if(i!=j)k.template block<D,D>(b.base,a.base).diagonal().array()+=w;
                }else{
                    Matrix v;
                    if(a.affine)v=w*b.J;
                    else if(b.affine)v=w*a.J.transpose();
                    else v.noalias()=w*a.J.transpose()*b.J;
                    k.template block<D,D>(a.base,b.base)+=v;
                    if(i!=j)k.template block<D,D>(b.base,a.base)+=v.transpose();
                }
            }
            if(!a.affine){
                auto dst=k.template block<D,D>(a.base,a.base);
                for(int d=0;d<D;++d)dst.noalias()+=scale*g(i,d)*a.H[d];
            }
        }
    }
    void add_hessian(const Hessian& H,const Values& g,Tangent& k,double scale=1.0)const{
        for(int i=0;i<M;++i)for(int j=0;j<M;++j){
            const double w=scale*H(i,j);if(w==0.0)continue;
            const auto& a=blocks[i];const auto& b=blocks[j];
            auto dst=k.template block<D,D>(a.base,b.base);
            if(a.affine&&b.affine)dst.diagonal().array()+=w;
            else if(a.affine)dst.noalias()+=w*b.J;
            else if(b.affine)dst.noalias()+=w*a.J.transpose();
            else dst.noalias()+=w*a.J.transpose()*b.J;
        }
        for(int i=0;i<M;++i){
            const auto& b=blocks[i];if(b.affine)continue;
            auto dst=k.template block<D,D>(b.base,b.base);
            for(int d=0;d<D;++d)dst.noalias()+=scale*g(i,d)*b.H[d];
        }
    }
};
// Generic scalar homogeneous quadratic form, summed over Cartesian lanes.
template<class H,class Y> double quadratic_value(const H& h,const Y& y){
    return 0.5*(y.array()*(h*y).array()).sum();
}
}
