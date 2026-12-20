#pragma once

namespace fem::tensor_expression {

enum class Operation {
    variable, constant, zero, identity, unit_derivative,
    add, negate, hadamard, matmul, dot, outer, cross, cofactor,
    reshape, slice, swap_axes, diagonal, symmetric, concatenate, stack,
    inverse, determinant, reciprocal, sin, cos, exp, sqrt, sinc2, cosc2
};

} // namespace fem::tensor_expression
