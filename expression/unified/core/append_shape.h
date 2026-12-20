#pragma once
#include "shape.h"

namespace fem::tensor_expression {

template<class A, class B>
struct AppendShape;

template<Index... A, Index... B>
struct AppendShape<Shape<A...>, Shape<B...>> {
    using type = Shape<A..., B...>;
};

template<class A, class B>
using append_shape = typename AppendShape<A, B>::type;

} // namespace fem::tensor_expression
