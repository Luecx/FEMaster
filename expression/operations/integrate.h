#pragma once
#include "arithmetic.h"
#include "slice.h"
namespace fem::tensor_expression {
// Fixed quadrature sum over a weight vector; no runtime graph loop.
template<Expr Weights,class F>
constexpr auto integrate(Weights w,F density) {
    static_assert(Weights::shape::rank==1);
    return [&]<Index... I>(std::index_sequence<I...>) {
        return (...+(at<I>(w)*density.template operator()<I>()));
    }(std::make_index_sequence<Weights::size>{});
}
}
