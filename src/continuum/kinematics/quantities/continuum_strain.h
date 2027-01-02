#pragma once

#include "detail/compose.h"
#include "../deformation_gradient.h"
#include "../cauchy_green_right.h"
#include "../cauchy_green_left.h"
#include "../../strain/strain_green_lagrange.h"
#include "../../strain/strain_hencky.h"

namespace fem::kinematics {

// Symmetric tensors use the same engineering-shear coordinate order as Strain.
// F uses column-major vec(F). The physical value is stored exactly once.
template<int N = 0, int Order = 0>
struct RightCauchyGreenQuantity;

template<int N = 0, int Order = 0>
struct GreenLagrangeStrainQuantity : Quantity<6,N,Order,GreenLagrangeStrain> {
    using Base = Quantity<6,N,Order,GreenLagrangeStrain>;
    using Base::Base;

    GreenLagrangeStrainQuantity transformed(const cos::Basis& from,
                                             const cos::Basis& to) const {
        GreenLagrangeStrainQuantity out(this->value.transformed(from,to));
        detail::linear_derivatives(out,*this,Strain::get_transformation_matrix(from,to));
        return out;
    }

    RightCauchyGreenQuantity<N,Order> right_cauchy_green() const;
};

template<int N = 0, int Order = 0>
using HenckyStrainQuantity = Quantity<6,N,Order,HenckyStrain>;

template<int N, int Order>
struct RightCauchyGreenQuantity : Quantity<6,N,Order,RightCauchyGreen> {
    using Base = Quantity<6,N,Order,RightCauchyGreen>;
    using Base::Base;

    GreenLagrangeStrainQuantity<N,Order> green_lagrange() const {
        GreenLagrangeStrainQuantity<N,Order> out(this->value.green_lagrange());
        detail::linear_derivatives(out,*this,Precision(0.5)*Mat6::Identity());
        return out;
    }

    // Derivatives of the spectral matrix logarithm are not implemented yet.
    HenckyStrainQuantity<N,Order> hencky() const requires(Order == 0) {
        return HenckyStrainQuantity<N,Order>(this->value.hencky());
    }
};

template<int N, int Order>
RightCauchyGreenQuantity<N,Order> GreenLagrangeStrainQuantity<N,Order>::right_cauchy_green() const {
    RightCauchyGreenQuantity<N,Order> out(this->value.right_cauchy_green());
    detail::linear_derivatives(out,*this,Precision(2)*Mat6::Identity());
    return out;
}

template<int N = 0, int Order = 0>
using LeftCauchyGreenQuantity = Quantity<6,N,Order,LeftCauchyGreen>;

template<int N = 0, int Order = 0>
struct DeformationGradientQuantity : Quantity<9,N,Order,DeformationGradient> {
    using Base = Quantity<9,N,Order,DeformationGradient>;
    using Base::Base;

    // q contains three global displacement components per node.
    template<int Nodes>
    DeformationGradientQuantity(const StaticVector<3*Nodes>& q,
                                const StaticMatrix<Nodes,3>& dNdX)
        requires(N == 3*Nodes) {
        Mat3 F = Mat3::Identity();
        this->zero_derivatives();
        for (Index a=0;a<Nodes;++a) {
            F.noalias() += q.template segment<3>(3*a)*dNdX.row(a);
            if constexpr (Base::has_jacobian)
                for (Index j=0;j<3;++j)
                    this->jacobian.template block<3,3>(3*j,3*a).diagonal().setConstant(dNdX(a,j));
        }
        this->value = DeformationGradient(F);
    }

private:
    // The local metric map is quadratic in the nine entries of F.
    // Its exact chain rule applies even if F itself is nonlinear in q.
    template<bool Right, class Result>
    Result metric(Result out, Precision scale = Precision(1)) const {
        using Value = decltype(out.value);
        Quantity<6,9,Order,Value> local(out.value);
        const Mat3& F = this->value.tensor();
        if constexpr (Base::has_jacobian) {
            for (Index a=0;a<9;++a) {
                Mat3 A = Mat3::Zero(); A.data()[a]=Precision(1);
                Mat3 d;
                if constexpr (Right) d = A.transpose()*F + F.transpose()*A;
                else d = A*F.transpose() + F*A.transpose();
                local.jacobian.col(a)=scale*Strain(d).voigt();
                if constexpr (Base::has_hessian) {
                    for (Index b=0;b<9;++b) {
                        Mat3 B=Mat3::Zero(); B.data()[b]=Precision(1);
                        Mat3 dd;
                        if constexpr (Right) dd=A.transpose()*B+B.transpose()*A;
                        else dd=A*B.transpose()+B*A.transpose();
                        const Vec6 components=scale*Strain(dd).voigt();
                        for (Index i=0;i<6;++i) local.hessian[i](a,b)=components(i);
                    }
                }
            }
        }
        detail::compose(local,*this,out);
        return out;
    }

public:
    RightCauchyGreenQuantity<N,Order> right_cauchy_green() const {
        return metric<true>(RightCauchyGreenQuantity<N,Order>(this->value.right_cauchy_green()));
    }

    LeftCauchyGreenQuantity<N,Order> left_cauchy_green() const {
        return metric<false>(LeftCauchyGreenQuantity<N,Order>(this->value.left_cauchy_green()));
    }

    GreenLagrangeStrainQuantity<N,Order> green_lagrange() const {
        return metric<true>(GreenLagrangeStrainQuantity<N,Order>(this->value.green_lagrange()), Precision(0.5));
    }

    HenckyStrainQuantity<N,Order> hencky() const requires(Order == 0) {
        return right_cauchy_green().hencky();
    }
};

} // namespace fem::kinematics
