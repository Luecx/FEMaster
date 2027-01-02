#pragma once

#include "../strain/strain.h"
#include <Eigen/LU>
#include <cmath>

namespace fem::detail {

// Non-template spectral/numerical routines shared by all derivative orders.
bool metric_positive_definite(const Mat3&);
Mat3 metric_stretch(const Mat3&);
Mat3 metric_log_strain(const Mat3&);
Mat3 hencky_metric(const Mat3&);

} // namespace fem::detail

namespace fem {

// Material and spatial metrics share their symmetric tensor coordinates.
template<int N, int Order>
struct CauchyGreenQuantity : Quantity<6,N,Order,Mat3> {
    using Base = Quantity<6,N,Order,Mat3>;
    CauchyGreenQuantity() : Base(Mat3::Identity()) {}
    explicit CauchyGreenQuantity(const Mat3& tensor) : Base(tensor) {}

    [[nodiscard]] const Mat3& tensor() const { return this->value; }
    [[nodiscard]] Mat3& tensor() requires(Order==0) { return this->value; }
    [[nodiscard]] bool is_positive_definite() const { return detail::metric_positive_definite(this->value); }
    [[nodiscard]] Precision jacobian() const { return std::sqrt(this->value.determinant()); }
    [[nodiscard]] Mat3 inverse() const { return this->value.inverse(); }
    [[nodiscard]] Vec3 invariants() const {
        const auto& t=this->value;
        const Precision first=t.trace();
        return Vec3(first,Precision(0.5)*(first*first-(t*t).trace()),t.determinant());
    }
    [[nodiscard]] DeformationGradientQuantity<N,Order> stretch() const requires(Order==0);
};

template<int N, int Order>
struct RightCauchyGreenQuantity : CauchyGreenQuantity<N,Order> {
    using Base = CauchyGreenQuantity<N,Order>;
    using Base::Base;
    [[nodiscard]] GreenLagrangeStrainQuantity<N,Order> green_lagrange() const;
    [[nodiscard]] HenckyStrainQuantity<N,Order> hencky() const requires(Order==0);
};

template<int N, int Order>
struct LeftCauchyGreenQuantity : CauchyGreenQuantity<N,Order> {
    using Base = CauchyGreenQuantity<N,Order>;
    using Base::Base;
};

template<int N, int Order>
struct GreenLagrangeStrainQuantity : StrainQuantity<N,Order> {
    using Base = StrainQuantity<N,Order>;
    using Base::Base;
    [[nodiscard]] GreenLagrangeStrainQuantity transformed(const cos::Basis& from,const cos::Basis& to) const {
        const Mat3 R=to.transpose()*from;
        GreenLagrangeStrainQuantity out(Mat3(R*this->value*R.transpose()));
        if constexpr (Order>=1)
            kinematics::detail::linear_derivatives(out,*this,Base::get_transformation_matrix(from,to));
        return out;
    }
    [[nodiscard]] bool is_valid() const { return right_cauchy_green().is_positive_definite(); }
    [[nodiscard]] RightCauchyGreenQuantity<N,Order> right_cauchy_green() const {
        Mat3 metric=Mat3::Identity()+Precision(2)*this->value;
        metric=Precision(0.5)*(metric+metric.transpose());
        RightCauchyGreenQuantity<N,Order> out(metric);
        kinematics::detail::linear_derivatives(out,*this,Precision(2)*Mat6::Identity());
        return out;
    }
};

template<int N, int Order>
struct HenckyStrainQuantity : StrainQuantity<N,Order> {
    using Base = StrainQuantity<N,Order>;
    using Base::Base;
    [[nodiscard]] HenckyStrainQuantity transformed(const cos::Basis& from,const cos::Basis& to) const {
        const Mat3 R=to.transpose()*from;
        HenckyStrainQuantity out(Mat3(R*this->value*R.transpose()));
        if constexpr (Order>=1)
            kinematics::detail::linear_derivatives(out,*this,Base::get_transformation_matrix(from,to));
        return out;
    }
    [[nodiscard]] Precision volumetric() const { return this->value.trace(); }
    [[nodiscard]] HenckyStrainQuantity deviator() const {
        HenckyStrainQuantity out(Mat3(this->value-(volumetric()/Precision(3))*Mat3::Identity()));
        if constexpr (Order>=1) {
            Mat6 map=Mat6::Identity();
            map.template topLeftCorner<3,3>().array()-=Precision(1)/Precision(3);
            kinematics::detail::linear_derivatives(out,*this,map);
        }
        return out;
    }
    [[nodiscard]] RightCauchyGreenQuantity<N,Order> right_cauchy_green() const requires(Order==0) {
        return RightCauchyGreenQuantity<N,Order>(detail::hencky_metric(this->value));
    }
};

// F is a general tensor; derivative rows are column-major vec(F).
template<int N, int Order>
struct DeformationGradientQuantity : Quantity<9,N,Order,Mat3> {
    using Base = Quantity<9,N,Order,Mat3>;
    DeformationGradientQuantity() : Base(Mat3::Identity()) {}
    explicit DeformationGradientQuantity(const Mat3& tensor) : Base(tensor) {}

    template<int Nodes>
    DeformationGradientQuantity(const StaticVector<3*Nodes>& q,const StaticMatrix<Nodes,3>& dNdX)
        requires(N==3*Nodes) : Base(Mat3::Identity()) {
        for (Index a=0;a<Nodes;++a) {
            this->value.noalias()+=q.template segment<3>(3*a)*dNdX.row(a);
            if constexpr (Order>=1)
                for (Index j=0;j<3;++j)
                    this->gradient.template block<3,3>(3*j,3*a).diagonal().setConstant(dNdX(a,j));
        }
    }

    [[nodiscard]] const Mat3& tensor() const { return this->value; }
    [[nodiscard]] Mat3& tensor() requires(Order==0) { return this->value; }
    [[nodiscard]] Precision jacobian() const { return this->value.determinant(); }
    [[nodiscard]] Mat3 inverse() const { return this->value.inverse(); }

    [[nodiscard]] RightCauchyGreenQuantity<N,Order> right_cauchy_green() const {
        return metric<true>(RightCauchyGreenQuantity<N,Order>(Mat3(this->value.transpose()*this->value)));
    }
    [[nodiscard]] LeftCauchyGreenQuantity<N,Order> left_cauchy_green() const {
        return metric<false>(LeftCauchyGreenQuantity<N,Order>(Mat3(this->value*this->value.transpose())));
    }
    [[nodiscard]] GreenLagrangeStrainQuantity<N,Order> green_lagrange() const {
        const Mat3 E=Precision(0.5)*(this->value.transpose()*this->value-Mat3::Identity());
        return metric<true>(GreenLagrangeStrainQuantity<N,Order>(E),Precision(0.5));
    }
    [[nodiscard]] HenckyStrainQuantity<N,Order> hencky() const requires(Order==0) {
        return right_cauchy_green().hencky();
    }
    [[nodiscard]] GreenLagrangeStrainQuantity<N,Order> green_lagrange_increment(const Mat3& increment) const requires(Order==0) {
        const Mat3 d=this->value.transpose()*increment;
        return GreenLagrangeStrainQuantity<N,Order>(Mat3(Precision(0.5)*(d+d.transpose())));
    }
    [[nodiscard]] DeformationGradientQuantity elastic_part(const DeformationGradient& Fp) const requires(Order==0) {
        return DeformationGradientQuantity(Mat3(this->value*Fp.inverse()));
    }
    [[nodiscard]] DeformationGradientQuantity plastic_part(const DeformationGradient& Fe) const requires(Order==0) {
        return DeformationGradientQuantity(Mat3(Fe.inverse()*this->value));
    }

private:
    template<bool Right,class Result>
    Result metric(Result out,Precision scale=Precision(1)) const {
        if constexpr (Order>=1) {
            Quantity<6,9,Order,Mat3> local(out.value);
            const Mat3& F=this->value;
            for (Index a=0;a<9;++a) {
                Mat3 A=Mat3::Zero(); A.data()[a]=Precision(1);
                Mat3 d;
                if constexpr (Right) d=A.transpose()*F+F.transpose()*A;
                else d=A*F.transpose()+F*A.transpose();
                local.gradient.col(a)=scale*Strain(d).voigt();
                if constexpr (Order>=2)
                    for (Index b=0;b<9;++b) {
                        Mat3 B=Mat3::Zero(); B.data()[b]=Precision(1);
                        Mat3 dd;
                        if constexpr (Right) dd=A.transpose()*B+B.transpose()*A;
                        else dd=A*B.transpose()+B*A.transpose();
                        const Vec6 components=scale*Strain(dd).voigt();
                        for (Index i=0;i<6;++i) local.hessian[i](a,b)=components(i);
                    }
            }
            kinematics::detail::compose(local,*this,out);
        }
        return out;
    }
};

template<int N,int Order>
DeformationGradientQuantity<N,Order> CauchyGreenQuantity<N,Order>::stretch() const requires(Order==0) {
    return DeformationGradientQuantity<N,Order>(detail::metric_stretch(this->value));
}

template<int N,int Order>
GreenLagrangeStrainQuantity<N,Order> RightCauchyGreenQuantity<N,Order>::green_lagrange() const {
    GreenLagrangeStrainQuantity<N,Order> out(Mat3(Precision(0.5)*(this->value-Mat3::Identity())));
    kinematics::detail::linear_derivatives(out,*this,Precision(0.5)*Mat6::Identity());
    return out;
}

template<int N,int Order>
HenckyStrainQuantity<N,Order> RightCauchyGreenQuantity<N,Order>::hencky() const requires(Order==0) {
    return HenckyStrainQuantity<N,Order>(detail::metric_log_strain(this->value));
}

} // namespace fem
