#pragma once
#include "primitive.h"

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

    // Cofactors and determinant in the scalar graph
    template<class Scalar>
    void lower_scalar(Scalar& scalar, const Index* in, Index* out) const;

    // out[0] = det(in)
    void evaluate(const double* in, double* out) const;

    // det(a) = a_0 c_0 + a_1 c_1 + a_2 c_2 from precomputed cofactors c
    static constexpr double value(const double* a, const std::array<double, 9>& c);

    // Cofactors c (written to c) and determinant node of a in the scalar graph
    template<class Scalar>
    static Index scalar(Scalar& scalar, const Index* a, std::array<Index, 9>& c);
};

} // namespace fem::tensor_expression
