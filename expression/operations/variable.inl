#pragma once
// Definitions of Variable. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Coefficient structure of a variable.
 *
 * Every coefficient gets its own numerical slot, which Kernel::bind writes.
 *
 * @param builder  Sparse builder.
 * @param self     This node.
 */
template<class Builder>
constexpr void Variable::sparse(Builder& builder, NodeId self) const {
    // One fresh slot per coefficient
    auto* dst = builder.components(self);
    const Index coefficients = builder.size(self);
    for (Index i = 0; i < coefficients; ++i) dst[i] = builder.new_slot();
}

} // namespace fem::tensor_expression
