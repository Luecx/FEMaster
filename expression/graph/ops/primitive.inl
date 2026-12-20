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

/**
 * @brief Scalar lowering of a primitive.
 *
 * The function itself is emitted once (if demanded). The recipes are emitted
 * afterwards as for every node; a primitive has none, so this only keeps the
 * lowering order identical to ordinary nodes.
 *
 * @param lowering  Scalar lowering state.
 * @param self      This node.
 */
template<class Derived>
template<class Lowering>
void Primitive<Derived>::lower(Lowering& lowering, NodeId self) const {
    // Emit the function into the scalar graph
    lowering.primitive(self, static_cast<const Derived&>(*this));

    // No recipes for primitives
    lowering.recipes(self);
}

} // namespace fem::tensor_expression
