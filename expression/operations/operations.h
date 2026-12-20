#pragma once
// Public entry of the tensor expression operations.
//
// Graph (graph/model/graph.h) includes every operation class with its typed
// frontend (ops.h) and their definitions (ops.inl). The headers below add the
// frontends that are compositions of several nodes, and differentiation.

#include "../graph/model/graph.h"

// Composite frontends
#include "arithmetic.h"
#include "divide.h"
#include "normalized.h"
#include "outputs.h"
#include "row.h"
#include "coefficient.h"
#include "sample.h"
#include "block_slice.h"
#include "map.h"
#include "integrate.h"
#include "rotate.h"
#include "rotation_matrix.h"

// Differentiation
#include "../differentiation/derivative.h"
#include "../differentiation/pullback.h"
#include "../differentiation/contracted_hessian.h"
#include "../differentiation/jacobian.h"
#include "../differentiation/hessian.h"
