#pragma once
// Definitions of Primitive. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Default constant folding of a primitive: none.
 *
 * @param in   Constant operand coefficients (unused).
 * @param out  Result coefficients (unused).
 * @return     false, the result needs value slots.
 */
template<class Derived>
constexpr bool Primitive<Derived>::fold(const double* in, double* out) const {
    (void) in;
    (void) out;
    return false;
}

/**
 * @brief Coefficient structure of a primitive.
 *
 * Delegates to the builder, which folds constant operands via Derived::fold
 * or reserves dedicated value slots for the result.
 *
 * @param builder  Sparse builder.
 * @param self     This node.
 */
template<class Derived>
template<class Builder>
constexpr void Primitive<Derived>::sparse(Builder& builder, NodeId self) const {
    // Folding and slot reservation are generic, only the function differs
    builder.primitive(self, static_cast<const Derived&>(*this));
}

} // namespace fem::tensor_expression
