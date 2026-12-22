/**
 * @file line4a.cpp
 * @brief Implements cubic Lagrange interpolation on the reference interval [-1,1].
 *
 * The nodes are equidistant. As in the quadratic line the two endpoints come
 * first, followed by the interior nodes at `r=-1/3` and `r=1/3`.
 *
 * @see Line4A
 */

#include "line4a.h"

namespace fem::model {

/**
 * Evaluates the four cubic Lagrange shape functions on `[-1,1]`.
 *
 * The first two entries correspond to the interval endpoints and the last two
 * entries to the interior nodes at `r=-1/3` and `r=1/3`.
 *
 * @param r Natural line coordinate.
 * @return Fixed-size vector of shape-function values.
 */
StaticMatrix<4, 1> Line4A::_shape_function(Precision r) const {
    // Evaluate the endpoint functions, then the interior functions
    StaticMatrix<4, 1> N;
    N(0) = (1 - r) * (9 * r * r - 1)     / 16.0;
    N(1) = (1 + r) * (9 * r * r - 1)     / 16.0;
    N(2) = 9 * (1 - r * r) * (1 - 3 * r) / 16.0;
    N(3) = 9 * (1 - r * r) * (1 + 3 * r) / 16.0;
    return N;
}

/**
 * Evaluates the first natural-coordinate derivatives of the cubic shape
 * functions.
 *
 * @param r Natural line coordinate.
 * @return Fixed-size vector containing `dN/dr` for all four nodes.
 */
StaticMatrix<4, 1> Line4A::shape_derivative(Precision r) const {
    // Differentiate the endpoint functions, then the interior functions
    StaticMatrix<4, 1> dN;
    dN(0) = (-27 * r * r + 18 * r + 1)    / 16.0;
    dN(1) = ( 27 * r * r + 18 * r - 1)    / 16.0;
    dN(2) = 9 * ( 9 * r * r - 2 * r - 3)  / 16.0;
    dN(3) = 9 * (-9 * r * r - 2 * r + 3)  / 16.0;
    return dN;
}

/**
 * Evaluates the second natural-coordinate derivatives of the cubic shape
 * functions.
 *
 * @param r Natural line coordinate.
 * @return Fixed-size vector containing `d²N/dr²` for all four nodes.
 */
StaticMatrix<4, 1> Line4A::shape_second_derivative(Precision r) const {
    // Differentiate the endpoint functions, then the interior functions
    StaticMatrix<4, 1> ddN;
    ddN(0) = (-54 * r + 18)     / 16.0;
    ddN(1) = ( 54 * r + 18)     / 16.0;
    ddN(2) = 9 * ( 18 * r - 2)  / 16.0;
    ddN(3) = 9 * (-18 * r - 2)  / 16.0;
    return ddN;
}
}  // namespace fem::model
