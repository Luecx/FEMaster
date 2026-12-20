#pragma once
#include "operation.h"

namespace fem::tensor_expression {

/**
 * @brief Common base of nonlinear primitives (sin, sqrt, inverse, ...).
 *
 * Ordinary nodes are sums of products of their operands, which the sparse
 * builder represents as recipes. A primitive is not: its coefficients are
 * computed by a dedicated numerical function. The sparse builder therefore
 * reserves own value slots for the result (NodeLayout::special_offset) and
 * the Kernel calls evaluate().
 *
 * If all operand coefficients are known constants, the primitive may fold
 * the result at compile time (fold returns true). Only rational primitives
 * can do this portably, because std::sin etc. are not constexpr in C++20.
 *
 * Derived classes provide:
 *  - fold(in, out)                          constant folding (optional)
 *  - evaluate(in, out)                      numerical evaluation
 *
 * Operands are limited to 9 coefficients (3 x 3 matrices).
 *
 * @tparam Derived  Concrete primitive (CRTP).
 */
template<class Derived>
struct Primitive : Operation {
    constexpr bool operator==(const Primitive&) const = default;

    // Default: no constant folding
    constexpr bool fold(const double* in, double* out) const;

    // Dedicated value slots or folded constants
    template<class Builder>
    constexpr void sparse(Builder& builder, NodeId self) const;
};

} // namespace fem::tensor_expression
