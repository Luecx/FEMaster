#pragma once
// Definitions of Operation. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Default forward derivative: reports a missing rule.
 *
 * Only reached for operations without a derivative rule that still depend on
 * the variable. The guard keeps the function a valid constexpr function: for
 * an invalid node id it returns instead of throwing.
 *
 * @param graph     Graph that owns the node (unused).
 * @param self      Node to differentiate.
 * @param variable  Differentiation variable (unused).
 * @return          Never returns for a valid node.
 */
constexpr NodeId Operation::differentiate(Graph& graph, NodeId self, NodeId variable) const {
    (void) graph;
    (void) variable;

    // Every operation that can depend on a variable overrides this hook
    if (self != invalid_node) throw std::logic_error("missing tensor derivative rule");
    return invalid_node;
}

/**
 * @brief Default reverse rule: reports a missing rule.
 *
 * @param adjoints  Reverse pass state (unused).
 * @param self      Node whose adjoint should be distributed.
 * @param bar       Adjoint of the node (unused).
 */
constexpr void Operation::pullback(Adjoints& adjoints, NodeId self, NodeId bar) const {
    (void) adjoints;
    (void) bar;

    // Only nodes on a path from the variable to the output reach this hook
    if (self != invalid_node) throw std::logic_error("missing tensor pullback rule");
}

/**
 * @brief Default scalar lowering of a node.
 *
 * The sparse plan already describes every demanded coefficient of an ordinary
 * node as a sum of products (a recipe). Lowering therefore only has to emit
 * these recipes. Primitives and the dense matrix product override this.
 *
 * @param lowering  Scalar lowering state.
 * @param self      Node to lower.
 */
template<class Lowering>
void Operation::lower(Lowering& lowering, NodeId self) const {
    // Emit sum-of-products recipes of this node
    lowering.recipes(self);
}

} // namespace fem::tensor_expression
