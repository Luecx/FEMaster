#pragma once
#include "contraction.h"
#include "rotation.h"
#include <cmath>

namespace fem::tensor_expression::detail {

constexpr std::array<double,9> cofactors(const double* a) {
    std::array<double,9> c{};
    for (Index i=0;i<9;++i)
        contraction_terms(Operation::cofactor,dimensions<Shape<3,3>>(),dimensions<Shape<3,3>>(),i,
            [&](Index j,Index k,double scale) { c[i]+=scale*a[j]*a[k]; });
    return c;
}

constexpr double determinant3(const double* a,const std::array<double,9>& c) {
    return a[0]*c[0]+a[1]*c[1]+a[2]*c[2];
}

} // namespace fem::tensor_expression::detail
