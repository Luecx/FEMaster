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

#if defined(__GNUC__) || defined(__clang__)
[[gnu::always_inline]]
#endif
constexpr std::array<double,9> cofactors(const double* a) {
    return {
        cofactor_entry<0>(a),cofactor_entry<1>(a),cofactor_entry<2>(a),
        cofactor_entry<3>(a),cofactor_entry<4>(a),cofactor_entry<5>(a),
        cofactor_entry<6>(a),cofactor_entry<7>(a),cofactor_entry<8>(a)
    };
}

constexpr double determinant3(const double* a,const std::array<double,9>& c) {
    return a[0]*c[0]+a[1]*c[1]+a[2]*c[2];
}

} // namespace fem::tensor_expression::detail
