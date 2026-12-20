#pragma once
// Included at the end of graph/model/graph.h, after Graph is complete.
// Include graph.h (or expression.h) instead of this file.

namespace fem::tensor_expression {

/**
 * @brief State of one reverse-mode pass (vector-Jacobian product).
 *
 * The pass computes the adjoint of one variable for a given output and seed,
 * i.e. seed^T d(output)/d(variable), as an ordinary tensor expression. No
 * dense local Jacobian is ever built. Nodes are visited from the output down
 * to the variable; each operation distributes the adjoint of its node to its
 * operands (pullback hook). Only ancestors that depend on the variable are
 * visited, and adjoint nodes created during the pass are not visited again.
 */
class Adjoints {
    Graph& graph_;

    // Dependency bit of the variable
    std::uint64_t mask_ = 0;

    // Accumulated adjoint per node (invalid_node: none yet)
    std::array<NodeId, max_nodes> adjoints_{};

    constexpr Adjoints(Graph& graph, NodeId variable)
        : graph_(graph)
        , mask_(graph.node(variable).dependencies) {
        adjoints_.fill(invalid_node);
    }

public:
    // Graph that receives the adjoint nodes
    constexpr Graph& graph() const { return graph_; }

    // Does the node depend on the variable of this pass
    constexpr bool depends(NodeId id) const { return (graph_.node(id).dependencies & mask_) != 0; }

    // Add a contribution to the adjoint of a node; independent nodes are skipped
    constexpr void accumulate(NodeId id, NodeId value) {
        if (!depends(id)) return;
        auto& dst = adjoints_[id];
        dst       = dst == invalid_node ? value : Add::make(graph_, dst, value);
    }

    // seed^T d(output)/d(variable), with the shape of the variable
    static constexpr NodeId run(Graph& graph, NodeId output, NodeId variable, NodeId seed);
};

} // namespace fem::tensor_expression
