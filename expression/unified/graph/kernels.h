#pragma once
#include "contraction.h"
#include "rotation.h"
#include <cmath>

namespace fem::tensor_expression::detail {

template<Index I>
constexpr double cofactor_entry(const double* a) {
    double c=0.;
    contraction_terms(Operation::cofactor,dimensions<Shape<3,3>>(),dimensions<Shape<3,3>>(),I,
        [&](Index j,Index k,double scale) { c+=scale*a[j]*a[k]; });
    return c;
}

constexpr std::array<double,9> cofactors(const double* a) {
    return [&]<Index... I>(std::index_sequence<I...>) {
        return std::array<double,9>{cofactor_entry<I>(a)...};
    }(std::make_index_sequence<9>{});
}

constexpr double determinant3(const double* a,const std::array<double,9>& c) {
    return a[0]*c[0]+a[1]*c[1]+a[2]*c[2];
}

} // namespace fem::tensor_expression::detail
