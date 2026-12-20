#pragma once
#include "slice.h"

namespace fem::tensor_expression {

template<Index I, Expr A>
constexpr auto row(A a) {
    return slice<I*A::shape::dims[1],A::shape::dims[1]>(a);
}
}
