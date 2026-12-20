#pragma once
// Definitions of all operations. The operation classes (ops.h) are needed by
// GraphNode and therefore by Graph, while most of their member functions need
// the complete Graph. This file is included at the end of graph.h, after
// Graph and Adjoints are complete. It must not be included anywhere else.

#include "../graph/rotation.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

// Base classes
#include "operation.inl"
#include "bilinear.inl"
#include "primitive.inl"
#include "scalar_function.inl"
#include "rodrigues.inl"

// Leaves
#include "zero.inl"
#include "constant.inl"
#include "identity.inl"
#include "unit_derivative.inl"
#include "variable.inl"

// Linear operations
#include "add.inl"
#include "negate.inl"

// Structural operations
#include "reshape.inl"
#include "slice.inl"
#include "swap_axes.inl"
#include "diagonal.inl"
#include "symmetric.inl"
#include "concatenate.inl"
#include "stack.inl"

// Bilinear products
#include "hadamard.inl"
#include "matmul.inl"
#include "dot.inl"
#include "outer.inl"
#include "cross.inl"
#include "cofactor.inl"

// Nonlinear primitives
#include "inverse.inl"
#include "determinant.inl"
#include "reciprocal.inl"
#include "sin.inl"
#include "cos.inl"
#include "exp.inl"
#include "sqrt.inl"
