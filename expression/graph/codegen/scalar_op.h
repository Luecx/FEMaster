#pragma once

namespace fem::tensor_expression::detail {
enum class ScalarOp { input, constant, add, multiply, divide, negate, sin, cos, exp, sqrt, sinc2, cosc2, matrix_entry };
}
