#pragma once
#include "operation.h"

// Leaves
#include "zero.h"
#include "constant.h"
#include "identity.h"
#include "unit_derivative.h"
#include "variable.h"

// Linear operations
#include "add.h"
#include "negate.h"

// Structural operations (pure index mappings)
#include "reshape.h"
#include "slice.h"
#include "swap_axes.h"
#include "diagonal.h"
#include "symmetric.h"
#include "concatenate.h"
#include "stack.h"

// Bilinear products
#include "bilinear.h"
#include "hadamard.h"
#include "matmul.h"
#include "dot.h"
#include "outer.h"
#include "cross.h"
#include "cofactor.h"

// Nonlinear primitives
#include "primitive.h"
#include "inverse.h"
#include "determinant.h"
#include "scalar_function.h"
#include "reciprocal.h"
#include "sin.h"
#include "cos.h"
#include "exp.h"
#include "sqrt.h"
#include "rodrigues.h"
#include "sinc2.h"
#include "cosc2.h"

#include <variant>

namespace fem::tensor_expression {

// All operations a graph node can hold.
//
// This list is the only place that enumerates the operations. A new operation
// is one class (header + .inl) plus one entry here and in ops.inl. Zero must
// stay first: a default constructed node is a zero.
using OperationVariant = std::variant<
    // Leaves
    Zero, Constant, Identity, UnitDerivative, Variable,
    // Linear operations
    Add, Negate,
    // Structural operations
    Reshape, Slice, SwapAxes, Diagonal, Symmetric, Concatenate, Stack,
    // Bilinear products
    Hadamard, Matmul, Dot, Outer, Cross, Cofactor,
    // Nonlinear primitives
    Inverse, Determinant, Reciprocal, Sin, Cos, Exp, Sqrt, Sinc2, Cosc2>;

} // namespace fem::tensor_expression
