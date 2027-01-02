#pragma once

#include "../quantity_fwd.h"
#include "../kinematics/quantities/detail/compose.h"
#include "../../cos/coordinate_system.h"

namespace fem::detail {
Mat6 strain_transformation_matrix(const cos::Basis& from_basis, const cos::Basis& to_basis);
}

namespace fem {

// The physical tensor is stored once. Independent derivative rows use
// engineering Voigt coordinates [xx, yy, zz, 2yz, 2xz, 2xy].
template<int N, int Order>
struct StrainQuantity : Quantity<6,N,Order,Mat3> {
    using Base = Quantity<6,N,Order,Mat3>;
    enum class Component : Index {XX, YY, ZZ, GammaYZ, GammaXZ, GammaXY};

    StrainQuantity() : Base(Mat3::Zero()) {}
    explicit StrainQuantity(const Vec6& v) : Base(Mat3::Zero()) {
        this->value << v(0), Precision(0.5)*v(5), Precision(0.5)*v(4),
                       Precision(0.5)*v(5), v(1), Precision(0.5)*v(3),
                       Precision(0.5)*v(4), Precision(0.5)*v(3), v(2);
    }
    explicit StrainQuantity(const Mat3& tensor)
        : Base(Mat3(Precision(0.5)*(tensor+tensor.transpose()))) {}

    Precision operator[](Component component) const {
        switch (component) {
            case Component::XX: return this->value(0,0);
            case Component::YY: return this->value(1,1);
            case Component::ZZ: return this->value(2,2);
            case Component::GammaYZ: return Precision(2)*this->value(1,2);
            case Component::GammaXZ: return Precision(2)*this->value(0,2);
            case Component::GammaXY: return Precision(2)*this->value(0,1);
        }
        return Precision(0);
    }
    void set(Component component, Precision v) {
        const Index i=static_cast<Index>(component);
        switch (component) {
            case Component::XX: this->value(0,0)=v; break;
            case Component::YY: this->value(1,1)=v; break;
            case Component::ZZ: this->value(2,2)=v; break;
            case Component::GammaYZ: this->value(1,2)=this->value(2,1)=Precision(0.5)*v; break;
            case Component::GammaXZ: this->value(0,2)=this->value(2,0)=Precision(0.5)*v; break;
            case Component::GammaXY: this->value(0,1)=this->value(1,0)=Precision(0.5)*v; break;
            default: return;
        }
        // Replacing a component with a scalar prescribes a constant.
        if constexpr (Base::has_jacobian) this->gradient.row(i).setZero();
        if constexpr (Base::has_hessian) this->hessian[i].setZero();
    }
    [[nodiscard]] const Mat3& tensor() const { return this->value; }
    [[nodiscard]] const Vec6 voigt() const {
        const auto& t=this->value;
        return Vec6(t(0,0),t(1,1),t(2,2),Precision(2)*t(1,2),Precision(2)*t(0,2),Precision(2)*t(0,1));
    }
    static Mat6 get_transformation_matrix(const cos::Basis& from_basis,const cos::Basis& to_basis) {
        return detail::strain_transformation_matrix(from_basis,to_basis);
    }
    [[nodiscard]] StrainQuantity transformed(const cos::Basis& from_basis,const cos::Basis& to_basis) const {
        const Mat3 R=to_basis.transpose()*from_basis;
        StrainQuantity out(Mat3(R*this->value*R.transpose()));
        if constexpr (Order>=1)
            kinematics::detail::linear_derivatives(out,*this,get_transformation_matrix(from_basis,to_basis));
        return out;
    }
};

} // namespace fem
