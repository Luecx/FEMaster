#pragma once

#include "nodal_rotation.h"

namespace fem::kinematics {

template<int Nodes>
struct DrillingStrain : KinematicQuantity<1,6*Nodes> {
    DrillingStrain(const StaticMatrix<3,Nodes>& positions,
                   const std::array<NodalRotation,Nodes>& rotations,
                   const StaticVector<Nodes>& n,
                   const StaticVector<Nodes>& na,
                   const StaticVector<Nodes>& nb, const Mat3& basis) {
        const Vec3 xa=positions*na, xb=positions*nb;
        Vec3 a1=Vec3::Zero(),a2=Vec3::Zero();
        std::array<KinematicQuantity<3,3>,Nodes> v1,v2;
        for (Index a=0;a<Nodes;++a) {
            v1[a]=rotations[a].rotate(basis.col(0));
            v2[a]=rotations[a].rotate(basis.col(1));
            a1.noalias()+=n(a)*v1[a].value;
            a2.noalias()+=n(a)*v2[a].value;
        }
        this->value(0)=Precision(0.5)*(a1.dot(xb)-a2.dot(xa));
        auto& H=this->hessian[0];
        H.setZero();
        for (Index a=0;a<Nodes;++a) {
            const Index tx=6*a, tr=tx+3;
            this->jacobian.template block<1,3>(0,tx)=
                (Precision(0.5)*(nb(a)*a1-na(a)*a2)).transpose();
            this->jacobian.template block<1,3>(0,tr)=
                Precision(0.5)*n(a)*(xb.transpose()*v1[a].jacobian-xa.transpose()*v2[a].jacobian);
            for (Index b=0;b<Nodes;++b) {
                const Index bx=6*b;
                auto block=H.template block<3,3>(bx,tr);
                block=Precision(0.5)*n(a)*(nb(b)*v1[a].jacobian-na(b)*v2[a].jacobian);
                H.template block<3,3>(tr,bx)=block.transpose();
            }
            auto diag=H.template block<3,3>(tr,tr);
            for (Index k=0;k<3;++k)
                diag.noalias()+=Precision(0.5)*n(a)*
                    (xb(k)*v1[a].hessian[k]-xa(k)*v2[a].hessian[k]);
        }
    }
};

} // namespace fem::kinematics
