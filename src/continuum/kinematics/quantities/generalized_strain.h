#pragma once

#include "continuum_strain.h"
#include "../../generalized/beam_generalized_strain.h"
#include "../../generalized/shell_generalized_strain.h"

namespace fem::kinematics {

template<int N = 0, int Order = 0>
using BeamGeneralizedStrainQuantity = Quantity<6,N,Order,BeamGeneralizedStrain>;

template<int N = 0, int Order = 0>
struct ShellGeneralizedStrainQuantity : Quantity<8,N,Order,ShellGeneralizedStrain> {
    using Base = Quantity<8,N,Order,ShellGeneralizedStrain>;
    using Base::Base;

    // Natural/tying coordinates are vector quantities, not physical local
    // shell strains. Apply the fixed reference-basis map before typing them.
    template<int K, class Derived>
    ShellGeneralizedStrainQuantity(const Quantity<K,N,Order>& natural,
                                    const Eigen::MatrixBase<Derived>& map)
        : Base(ShellGeneralizedStrain(Vec8(map*natural.value))) {
        detail::linear_derivatives(*this,natural,map);
    }

    ShellGeneralizedStrainQuantity transformed(const Mat2& rotation) const {
        ShellGeneralizedStrainQuantity out(this->value.transformed(rotation));
        detail::linear_derivatives(out,*this,ShellGeneralizedStrain::transformation(rotation));
        return out;
    }

    GreenLagrangeStrainQuantity<N,Order> at_thickness(Precision z) const {
        GreenLagrangeStrainQuantity<N,Order> out(this->value.at_thickness(z));
        detail::linear_derivatives(out,*this,ShellGeneralizedStrain::thickness_map(z));
        return out;
    }
};

} // namespace fem::kinematics
