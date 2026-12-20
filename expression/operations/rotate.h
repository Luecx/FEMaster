#pragma once
#include "../graph/model/graph.h"
#include "arithmetic.h"
#include "dot.h"
#include "cross.h"
#include "scalar_function.h"

namespace fem::tensor_expression {

template<Expr T, Expr V>
constexpr auto rotate(T theta, V vector) {
    auto tt = dot(theta,theta);
    auto a = scalar_function<Operation::sinc2>(tt);
    auto b = scalar_function<Operation::cosc2>(tt);
    auto w = cross(theta,vector);
    return vector + a*w + b*cross(theta,w);
}

} // namespace fem::tensor_expression
