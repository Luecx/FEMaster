#pragma once
#include "node.h"
#include "limits.h"

namespace fem::tensor_expression {

struct GraphData {
    std::array<GraphNode, max_nodes> nodes{};
    std::array<NodeId, max_edges> edges{};
    std::array<NodeId, max_inputs> inputs{};
    Index node_count = 0, edge_count = 0, input_count = 0;

    constexpr NodeId child(NodeId id, Index i) const {
        return edges[nodes[id].first_child + i];
    }
};

} // namespace fem::tensor_expression
