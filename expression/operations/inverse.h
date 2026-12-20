#pragma once
#include "primitive.h"
#include "../graph/model/expression.h"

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

    // out = in^-1
    void evaluate(const double* in, double* out) const;
};

// Frontend: inverse of a 3 x 3 matrix
template<Expr A>
constexpr auto inverse(A a) {
    static_assert(std::same_as<typename A::shape, Shape<3, 3>>);
    return Expression<Shape<3, 3>>{a.graph, Inverse::make(*a.graph, a.id)};
}

} // namespace fem::tensor_expression
