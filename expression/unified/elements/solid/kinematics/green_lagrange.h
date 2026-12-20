#pragma once
#include "../../../expression.h"

namespace unified_brick {
using namespace fem::tensor_expression;
constexpr auto green_lagrange(Graph& g,auto F) {
    auto e = 0.5*(transpose(F)*F-g.identity<3>());

    // Engineering shear convention: xx, yy, zz, yz, xz, xy.
    auto E = stack(at<0>(e),at<4>(e),at<8>(e),2.*at<5>(e),2.*at<2>(e),2.*at<1>(e));
    return E;
}
}
