#pragma once

#include "../quantity_fwd.h"
#include "../quantity.h"

namespace fem {

// [epsilon, gamma_2, gamma_3, kappa_1, kappa_2, kappa_3] in the section frame.
template<int N, int Order>
struct BeamGeneralizedStrainQuantity : Quantity<6,N,Order> {
    using Base=Quantity<6,N,Order>;
    enum class Component : Index {Epsilon,Gamma2,Gamma3,Kappa1,Kappa2,Kappa3};
    BeamGeneralizedStrainQuantity() : Base(Vec6::Zero()) {}
    explicit BeamGeneralizedStrainQuantity(const Vec6& values) : Base(values) {}
    BeamGeneralizedStrainQuantity(const Vec3& translational,const Vec3& rotational)
        : Base(Vec6::Zero()) {
        this->value.template head<3>()=translational;
        this->value.template tail<3>()=rotational;
    }
    Precision& operator[](Component c) requires(Order==0) {return this->value(static_cast<Index>(c));}
    Precision operator[](Component c) const {return this->value(static_cast<Index>(c));}
    [[nodiscard]] Vec3 translational() const {return this->value.template head<3>();}
    [[nodiscard]] Vec3 rotational() const {return this->value.template tail<3>();}
    [[nodiscard]] const Vec6& values() const {return this->value;}
    [[nodiscard]] Vec6& values() requires(Order==0) {return this->value;}
};

} // namespace fem
