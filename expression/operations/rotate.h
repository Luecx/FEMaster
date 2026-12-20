#pragma once
#include "../graph/model/graph.h"
#include "arithmetic.h"
#include "dot.h"
#include "cross.h"
#include "sinc2.h"
#include "cosc2.h"

namespace fem::tensor_expression {

template<Expr T, Expr V>
constexpr auto rotate(T theta, V vector) {
    auto tt = dot(theta,theta);
    auto a = Sinc2::expression(tt);
    auto b = Cosc2::expression(tt);
    auto w = cross(theta,vector);
    return vector + a*w + b*cross(theta,w);
}

} // namespace fem::tensor_expression
