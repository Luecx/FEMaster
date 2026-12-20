#pragma once
// Definitions of Graph members that dispatch to the operations. Included at
// the end of graph.h, after all operations are defined.

namespace fem::tensor_expression {

/**
 * @brief Derivative of a node with respect to a variable.
 *
 * The result has shape (shape(node), shape(variable)) and is memoized per
 * node and variable. Independent nodes give a structural zero and the
 * variable itself a unit derivative. Every other node asks its operation for
 * the derivative rule, which recursively differentiates the operands.
 *
 * @param id  Node to differentiate.
 * @param v   Variable node.
 * @return    Node id of d(id)/d(v).
 */
constexpr NodeId Graph::differentiate(NodeId id, NodeId v) {
    if (!is<Variable>(v)) throw std::logic_error("differentiate with respect to a variable");

    // Cache lookup
    const auto input = as<Variable>(v).index;
    if (auto cached = derivatives_[id][input]) return cached - 1;

    // Shapes of variable and result
    const auto var_shape    = node(v).shape;
    const auto result_shape = append(node(id).shape, var_shape);

    NodeId result;
    if (!(node(id).dependencies & (std::uint64_t{1} << input))) {
        // Independent of the variable
        result = Zero::make(*this, result_shape);
    } else if (id == v) {
        // dv/dv
        result = UnitDerivative::make(*this, result_shape, var_shape.size());
    } else {
        // Rule of the operation. The node is copied: inserting new nodes
        // never touches it, but a copy keeps the dispatch independent of the
        // node storage
        const GraphNode n = node(id);
        result = n.visit([&](const auto& op) { return op.differentiate(*this, id, v); });
    }

    derivatives_[id][input] = result + 1;
    return result;
}

} // namespace fem::tensor_expression
