#pragma once
#include "bilinear.h"

namespace fem::tensor_expression {

/**
 * @brief Coefficient-wise product, including scaling by a scalar.
 *
 * Both operands have the same shape, or one of them is a scalar (rank 0),
 * which then scales every coefficient of the other one.
 */
struct Hadamard : Bilinear<Hadamard> {
    constexpr bool operator==(const Hadamard&) const = default;

    // Shape of the non-scalar operand (validates equal shapes)
    static constexpr Dimensions shape(Dimensions left, Dimensions right);

    // c_i = a_i * b_i (scalars use index 0)
    template<class Visit>
    static constexpr void terms(const Dimensions& left, const Dimensions& right, Index i, Visit visit);

    // abar += bar * b, bbar += bar * a (dot product for a scalar operand)
    constexpr void adjoint(Adjoints& adjoints, NodeId self, NodeId bar) const;
};

// Frontend: coefficient-wise product (one operand may be a scalar)
template<Expr A, Expr B>
constexpr auto hadamard(A a, B b) { return Hadamard::expression(a, b); }

} // namespace fem::tensor_expression
