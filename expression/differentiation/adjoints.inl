#pragma once
// Definition of Adjoints::run. Included at the end of graph/model/graph.h,
// after all operations are defined.

namespace fem::tensor_expression {

/**
 * @brief Runs a reverse pass.
 *
 * The seed has the shape of the output. Nodes are processed in decreasing id
 * order, which is a reverse topological order because operands always have
 * smaller ids than their users. When a node is reached, its adjoint is
 * complete and is handed to the pullback hook of its operation.
 *
 * @param graph     Graph to extend with the adjoint expression.
 * @param output    Output node.
 * @param variable  Variable node to differentiate with respect to.
 * @param seed      Seed with the shape of output.
 * @return          Node id of the adjoint of variable.
 */
constexpr NodeId Adjoints::run(Graph& graph, NodeId output, NodeId variable, NodeId seed) {
    // Only variables, seed shape must match the output
    if (!graph.is<Variable>(variable)) throw std::logic_error("pullback requires a variable");
    if (!(graph.node(output).shape == graph.node(seed).shape)) throw std::logic_error("pullback seed shape mismatch");

    Adjoints pass(graph, variable);

    // Output independent of the variable: zero adjoint
    if (!pass.depends(output)) return Zero::make(graph, graph.node(variable).shape);

    // The seed is the adjoint of the output
    pass.adjoints_[output] = seed;

    // The highest primal node is the output. Newly created adjoint nodes have
    // larger ids and are deliberately not visited in this pass
    for (NodeId id = output + 1; id-- > 0;) {
        const auto bar = pass.adjoints_[id];
        if (bar == invalid_node || id == variable) continue;

        // Copy, see Graph::differentiate
        const GraphNode n = graph.node(id);
        n.visit([&](const auto& op) { op.pullback(pass, id, bar); });
    }

    // Variable not reached: zero adjoint
    const auto result = pass.adjoints_[variable];
    return result == invalid_node ? Zero::make(graph, graph.node(variable).shape) : result;
}

} // namespace fem::tensor_expression
