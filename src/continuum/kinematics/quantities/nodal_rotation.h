#pragma once

#include "../../quantity.h"
#include "../../../math/so3.h"

namespace fem::kinematics {

// vec(R) is column-major; inputs are total axis-angle components.
template<int Order = 0>
struct NodalRotation : Quantity<9,3,Order,Mat3> {
    using Base = Quantity<9,3,Order,Mat3>;

    explicit NodalRotation(const Vec3& theta) {
        if constexpr (Order == 0) this->value = math::so3::rotation_matrix(theta);
        else {
            std::array<Mat3,3> d;
            if constexpr (Base::has_hessian) {
                std::array<std::array<Mat3,3>,3> dd;
                math::so3::rotation_matrix_second_derivatives(theta,this->value,d,dd);
                for (Index a=0;a<3;++a)
                    for (Index b=0;b<3;++b)
                        for (Index i=0;i<9;++i) this->hessian[i](a,b)=dd[a][b].data()[i];
            } else math::so3::rotation_matrix_first_derivatives(theta,this->value,d);
            for (Index a=0;a<3;++a)
                this->gradient.col(a)=Eigen::Map<const StaticVector<9>>(d[a].data());
        }
    }

    Quantity<3,3,Order> rotate(const Vec3& reference) const {
        Quantity<3,3,Order> out(Vec3(this->value*reference));
        if constexpr (Base::has_jacobian)
            for (Index k=0;k<3;++k)
                out.gradient.noalias() += reference(k)*this->gradient.template block<3,3>(3*k,0);
        if constexpr (Base::has_hessian)
            for (Index k=0;k<3;++k)
                for (Index i=0;i<3;++i)
                    out.hessian[i].noalias() += reference(k)*this->hessian[3*k+i];
        return out;
    }
};

} // namespace fem::kinematics
