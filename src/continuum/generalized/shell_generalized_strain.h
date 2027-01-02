#pragma once

#include "../strain/strain_green_lagrange.h"

namespace fem::detail {
Mat8 shell_strain_transformation(const Mat2& rotation);
StaticMatrix<6,8> shell_strain_thickness_map(Precision z);
}

namespace fem {

// [epsilon_xx, epsilon_yy, gamma_xy, kappa_xx, kappa_yy, kappa_xy, gamma_xz, gamma_yz]
template<int N, int Order>
struct ShellGeneralizedStrainQuantity : Quantity<8,N,Order> {
    using Base=Quantity<8,N,Order>;
    enum class Component : Index {EpsilonXX,EpsilonYY,GammaXY,KappaXX,KappaYY,KappaXY,GammaXZ,GammaYZ};
    ShellGeneralizedStrainQuantity() : Base(Vec8::Zero()) {}
    explicit ShellGeneralizedStrainQuantity(const Vec8& values) : Base(values) {}
    Precision& operator[](Component c) requires(Order==0) {return this->value(static_cast<Index>(c));}
    Precision operator[](Component c) const {return this->value(static_cast<Index>(c));}
    [[nodiscard]] Vec3 membrane() const {return this->value.template head<3>();}
    [[nodiscard]] Vec3 curvature() const {return this->value.template segment<3>(3);}
    [[nodiscard]] Vec2 transverse_shear() const {return this->value.template tail<2>();}
    [[nodiscard]] const Vec8& values() const {return this->value;}
    [[nodiscard]] Vec8& values() requires(Order==0) {return this->value;}

    // Natural components are not yet local physical generalized strains.
    template<int K,class Derived>
    ShellGeneralizedStrainQuantity(const Quantity<K,N,Order>& natural,
                                    const Eigen::MatrixBase<Derived>& map)
        : Base(Vec8(map*natural.value)) {
        kinematics::detail::linear_derivatives(*this,natural,map);
    }
    [[nodiscard]] static Mat8 transformation(const Mat2& rotation) {
        return detail::shell_strain_transformation(rotation);
    }
    [[nodiscard]] ShellGeneralizedStrainQuantity transformed(const Mat2& rotation) const {
        const Mat8 map=transformation(rotation);
        ShellGeneralizedStrainQuantity out(Vec8(map*this->value));
        kinematics::detail::linear_derivatives(out,*this,map);
        return out;
    }
    [[nodiscard]] static StaticMatrix<6,8> thickness_map(Precision z) {
        return detail::shell_strain_thickness_map(z);
    }
    [[nodiscard]] GreenLagrangeStrainQuantity<N,Order> at_thickness(Precision z) const {
        const auto map=thickness_map(z);
        GreenLagrangeStrainQuantity<N,Order> out(Vec6(map*this->value));
        kinematics::detail::linear_derivatives(out,*this,map);
        return out;
    }
};

} // namespace fem
