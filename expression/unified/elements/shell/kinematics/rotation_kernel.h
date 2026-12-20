#pragma once
#include "../../../expression.h"

namespace unified_shell {
using namespace fem::tensor_expression;

// One nodal rotation, evaluated once per node and shared by every point.
inline constexpr auto rotation_kernel=[](Graph& g) {
    auto theta=g.variable<3>();
    auto I=g.identity<3>();
    auto R=transpose(stack(rotate(theta,slice<0,3>(I)),
                           rotate(theta,slice<3,3>(I)),
                           rotate(theta,slice<6,3>(I))));
    auto dR=derivative(R,theta);
    return outputs(R,dR,derivative(dR,theta));
};
}
