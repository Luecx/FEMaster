#pragma once
#include "data.h"
#include "expression.h"
#include <algorithm>
#include <initializer_list>
#include <vector>

namespace fem::tensor_expression {

/**
 * @brief Tensor expression graph.
 *
 * The graph owns the nodes, the operand edges and the input list. It only
 * provides generic services: insertion with structural common subexpression
 * elimination, creation of inputs and memoized differentiation. Everything
 * that is specific to one operation (validation, simplification, derivative
 * and reverse rules, coefficient structure, lowering) lives in the operation
 * classes of operations/. Operations are created through their static make().
 *
 * All storage is fixed size, so a graph can be built and analysed in
 * constant evaluation.
 */
class Graph {
    GraphData data_;

    // Derivative memoization keyed by node and input, not by nested types.
    // Zero denotes a cache miss; ids are stored offset by one
    std::array<std::array<NodeId, max_inputs>, max_nodes> derivatives_{};

    // Two nodes are interchangeable if operation (including parameters),
    // shape and operands agree. Cheap integer tests come first; comparing the
    // operation parameters goes through std::variant and is the most
    // expensive test in constant evaluation, so it is done last
    constexpr bool equivalent(const GraphNode& n, const NodeId* children, NodeId id) const {
        const auto& other = node(id);

        // Kind, operand count and shape
        if (n.kind != other.kind || n.child_count != other.child_count) return false;
        if (!(n.shape == other.shape)) return false;

        // Operands
        for (Index i = 0; i < n.child_count; ++i)
            if (data_.child(id, i) != children[i]) return false;

        // Operation parameters
        return n.op == other.op;
    }

    // Insert a new input
    template<class S>
    constexpr Expression<S> declare(bool internal) {
        if (data_.input_count == max_inputs) throw std::logic_error("too many inputs");

        // The input index is also the dependency bit of the variable
        Variable op;
        op.index    = data_.input_count;
        op.internal = internal;

        const auto id = insert(op, dimensions<S>(), {}, std::uint64_t{1} << op.index);
        data_.inputs[data_.input_count++] = id;
        return {this, id};
    }

public:
    // Raw node and edge storage
    constexpr const GraphData& data() const { return data_; }

    // Node by id
    constexpr const GraphNode& node(NodeId id) const { return data_.nodes[id]; }

    // Operand i of a node
    constexpr NodeId child(NodeId id, Index i) const { return data_.child(id, i); }

    // Position of operation Op in OperationVariant (the node kind)
    template<class Op>
    static constexpr Index kind = OperationVariant(std::in_place_type<Op>).index();

    // Does the node hold operation Op. Compares the cached kind, which is much
    // cheaper in constant evaluation than querying the variant
    template<class Op>
    constexpr bool is(NodeId id) const { return node(id).kind == kind<Op>; }

    // Operation object of a node known to hold Op
    template<class Op>
    constexpr const Op& as(NodeId id) const { return std::get<Op>(node(id).op); }

    // Structural zero test, used by all constructors for zero folding
    constexpr bool is_zero(NodeId id) const { return is<Zero>(id); }

    // Insert a node, or return an existing equivalent node (structural CSE)
    constexpr NodeId insert(const OperationVariant& op, Dimensions shape, const NodeId* children, Index count,
                            std::uint64_t dependencies = 0) {
        // Node with local information only; dependencies are inherited from operands
        GraphNode n;
        n.op           = op;
        n.kind         = op.index();
        n.shape        = shape;
        n.child_count  = count;
        n.dependencies = dependencies;
        for (Index i = 0; i < count; ++i) n.dependencies |= node(children[i]).dependencies;

        // Structural CSE: same operation, shape and operands give the same node
        for (NodeId id = 0; id < data_.node_count; ++id)
            if (equivalent(n, children, id)) return id;

        // Fixed compile-time capacity
        if (data_.node_count == max_nodes || data_.edge_count + count > max_edges)
            throw std::logic_error("tensor graph capacity exceeded");

        // Append edges and node
        n.first_child = data_.edge_count;
        for (Index i = 0; i < count; ++i) data_.edges[data_.edge_count++] = children[i];
        const NodeId id = data_.node_count++;
        data_.nodes[id] = n;
        return id;
    }

    // Convenience overload for a fixed operand list
    constexpr NodeId insert(const OperationVariant& op, Dimensions shape, std::initializer_list<NodeId> children = {},
                            std::uint64_t dependencies = 0) {
        return insert(op, shape, children.begin(), children.size(), dependencies);
    }

    // Constant tensor (scalar by default)
    template<class S = Shape<>>
    constexpr Expression<S> constant(double value) {
        return {this, Constant::make(*this, dimensions<S>(), value)};
    }

    // Input tensor, bound by the caller in declaration order
    template<class S>
    constexpr Expression<S> variable() { return declare<S>(false); }

    template<Index... D>
    constexpr auto variable() { return declare<Shape<D...>>(false); }

    // Element-local unknown: an explicitly bound input, marked for inspection
    template<Index... D>
    constexpr auto internal() { return declare<Shape<D...>>(true); }

    // N x N identity
    template<Index N>
    constexpr Expression<Shape<N, N>> identity() {
        return {this, Identity::make(*this, N)};
    }

    // Derivative d(node)/d(variable), memoized (see graph.inl)
    constexpr NodeId differentiate(NodeId id, NodeId v);
};

} // namespace fem::tensor_expression

// The reverse pass and the definitions of all operations need the complete
// Graph. Functions that dispatch to the operations (Graph::differentiate,
// Adjoints::run) are defined last: some hooks are members of class templates
// (Bilinear, ScalarFunction, ...), and Clang only evaluates them in constant
// expressions if their definitions precede the dispatching code
#include "../../differentiation/adjoints.h"
#include "../../operations/ops.inl"
#include "graph.inl"
#include "../../differentiation/adjoints.inl"
