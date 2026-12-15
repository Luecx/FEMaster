#pragma once
#include <Eigen/Dense>
#include <array>
namespace fem::expression {
// Analytic local primitive R(theta)*v. Rotation provider supplies R, dR,
// d²R (e.g. FEMaster SO(3), including its small-angle treatment).
struct RotatedVector {
    Eigen::Vector3d value;
    Eigen::Matrix3d J;
    std::array<Eigen::Matrix3d,3> H;
    template<class Rotation,class V> RotatedVector(const Rotation& r,const V& v){
        value=r.value*v;
        for(int a=0;a<3;++a)J.col(a)=r.d1[a]*v;
        for(int a=0;a<3;++a)for(int b=0;b<3;++b){
            const Eigen::Vector3d second=r.d2[a][b]*v;
            for(int d=0;d<3;++d)H[d](a,b)=second(d);
        }
    }
};
}
