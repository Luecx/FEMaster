#pragma once
#include "reshape.h"
#include "slice.h"

namespace fem::tensor_expression {

template<Index I,Index N,Expr A>
constexpr auto sample(A a) {
    return reshape<Shape<N,N>>(slice<I*N*N,N*N>(a));
}
}
