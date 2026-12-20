#pragma once
#include "../graph/shape.h"
#include <utility>

namespace fem::tensor_expression {

template<Dimensions D, Index... I>
auto shape_from(std::index_sequence<I...>) -> Shape<D.dims[I]...>;

template<Dimensions D>
using ShapeOf = decltype(shape_from<D>(std::make_index_sequence<D.rank>{}));

} // namespace fem::tensor_expression
