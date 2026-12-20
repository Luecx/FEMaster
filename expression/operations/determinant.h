#pragma once
#include "primitive.h"
#include "../graph/model/expression.h"

namespace fem::tensor_expression {

/**
 * @brief Determinant of a 3 x 3 matrix.
 *
 * Computed by cofactor expansion along the first row. The derivative uses
 * d(det A) = <cof(A), dA>, with the cofactor matrix as a bilinear node.
 */
struct Determinant : Primitive<Determinant> {
    constexpr bool operator==(const Determinant&) const = default;

    // det(a) for a 3 x 3 node a
    static constexpr NodeId make(Graph& graph, NodeId a);

    // d(det A) = <cof(A), dA>
    constexpr NodeId differentiate(Graph& graph, NodeId self, NodeId variable) const;

    // Abar += bar * cof(A)
    constexpr void pullback(Adjoints& adjoints, NodeId self, NodeId bar) const;

    // Always folds constant matrices (polynomial)
    constexpr bool fold(const double* in, double* out) const;

    // out[0] = det(in)
    void evaluate(const double* in, double* out) const;

    // det(a) = a_0 c_0 + a_1 c_1 + a_2 c_2 from precomputed cofactors c
    static constexpr double value(const double* a, const std::array<double, 9>& c);
};

// Frontend: determinant of a 3 x 3 matrix
template<Expr A>
constexpr auto determinant(A a) {
    static_assert(std::same_as<typename A::shape, Shape<3, 3>>);
    return Expression<Shape<>>{a.graph, Determinant::make(*a.graph, a.id)};
}

} // namespace fem::tensor_expression
