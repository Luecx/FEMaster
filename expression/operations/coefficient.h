#pragma once
#include "slice.h"
namespace fem::tensor_expression {
template<Index R,Index C,Expr A>
constexpr auto coefficient(A a) {
    static_assert(A::shape::rank==2 && R<A::shape::dims[0] && C<A::shape::dims[1]);
    return at<R*A::shape::dims[1]+C>(a);
}
}
