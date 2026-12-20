#pragma once
#include "../shape.h"
#include <vector>

namespace fem::tensor_expression::detail {
struct MatrixProduct { Index rows,inner,cols; std::vector<Index> left,right; bool upper_triangle=false; };
}
