#pragma once
#include "primitive.h"

namespace fem::tensor_expression {

/**
 * @brief Inverse of a 3 x 3 matrix.
 *
 * Computed in closed form, A^-1 = cof(A)^T / det(A), as one native operation.
 */
struct Inverse : Primitive<Inverse> {
    constexpr bool operator==(const Inverse&) const = default;

    // a^-1 for a 3 x 3 node a
    static constexpr NodeId make(Graph& graph, NodeId a);

    // d(A^-1) = -A^-1 dA A^-1
    constexpr NodeId differentiate(Graph& graph, NodeId self, NodeId variable) const;

    // Abar += -A^-T bar A^-T
    constexpr void pullback(Adjoints& adjoints, NodeId self, NodeId bar) const;

    // Folds constant, regular matrices
    constexpr bool fold(const double* in, double* out) const;

    // Cofactors, determinant and inverse in the scalar graph
    template<class Scalar>
    void lower_scalar(Scalar& scalar, const Index* in, Index* out) const;

    // out = in^-1
    void evaluate(const double* in, double* out) const;
};

} // namespace fem::tensor_expression
