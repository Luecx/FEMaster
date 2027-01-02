#pragma once

#include "quantity.h"
#include "../math/so3.h"

namespace fem::kinematics {

// Value is vec(R), column-major, differentiated with respect to the three
// total axis-angle components (the convention used by the existing FRT shell).
struct NodalRotation : KinematicQuantity<9,3> {
    NodalRotation() = default;
    explicit NodalRotation(const Vec3& theta) {
        Mat3 R;
        std::array<Mat3,3> d;
        std::array<std::array<Mat3,3>,3> dd;
        math::so3::rotation_matrix_second_derivatives(theta,R,d,dd);
        value = Eigen::Map<const StaticVector<9>>(R.data());
        for (Index a = 0; a < 3; ++a) {
            jacobian.col(a) = Eigen::Map<const StaticVector<9>>(d[a].data());
            for (Index b = 0; b < 3; ++b)
                for (Index i = 0; i < 9; ++i) hessian[i](a,b) = dd[a][b].data()[i];
        }
    }

    // Apply R to a constant reference vector without building a 3x9 transform.
    KinematicQuantity<3,3> rotate(const Vec3& reference) const {
        KinematicQuantity<3,3> out;
        out.value.noalias() = Eigen::Map<const Mat3>(value.data()) * reference;
        out.jacobian.setZero();
        for (auto& h : out.hessian) h.setZero();
        for (Index k = 0; k < 3; ++k) {
            out.jacobian.noalias() += reference(k) * jacobian.template block<3,3>(3*k,0);
            for (Index i = 0; i < 3; ++i)
                out.hessian[i].noalias() += reference(k) * hessian[3*k+i];
        }
        return out;
    }
};

} // namespace fem::kinematics
