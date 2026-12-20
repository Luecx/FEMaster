#pragma once
#include "scalar_op.h"
#include "../shape.h"

namespace fem::tensor_expression::detail {
struct ScalarNode { ScalarOp op; Index a,b; double value; };
}
