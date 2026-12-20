#pragma once
#include "graph.h"

namespace fem::tensor_expression::detail {

struct OperandIndices {
    Index left=0,right=0,left_stride=1,right_stride=1;
};

} // namespace fem::tensor_expression::detail
