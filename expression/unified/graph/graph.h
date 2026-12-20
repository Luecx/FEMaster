#pragma once
#include "shape.h"
#include <cstdint>
#include <initializer_list>
#include <algorithm>

namespace fem::tensor_expression {

enum class Operation {
    variable, constant, zero, identity, unit_derivative,
    add, negate, hadamard, matmul, dot, outer, cross, cofactor,
    reshape, slice, swap_axes, diagonal, symmetric, concatenate, stack,
    inverse, determinant, reciprocal, sin, cos, exp, sqrt, sinc2, cosc2
};

// A node stores local information only, never the expression history.
struct GraphNode {
    Operation op = Operation::zero;
    Dimensions shape{};
    Dimensions left{}, right{}, axes{}; // original operands/extra axes of bilinear operations
    Index right_mask = 0;               // derivative axes belonging to the right operand
    Index first_child = 0, child_count = 0;
    Index p = 0, q = 0;                 // local parameters (axis, slice offset, etc.)
    double value = 0.0;
    std::uint64_t dependencies = 0;
};

constexpr bool is_bilinear(Operation op) {
    return op == Operation::hadamard || op == Operation::matmul ||
           op == Operation::dot || op == Operation::outer ||
           op == Operation::cross || op == Operation::cofactor;
}

constexpr Dimensions bilinear_shape(Operation op, Dimensions a, Dimensions b) {
    if (op == Operation::hadamard) {
        if (a.rank && b.rank && !(a == b)) throw std::logic_error("hadamard shape mismatch");
        return a.rank ? a : b;
    }
    if (op == Operation::matmul) {
        if (a.rank != 2 || (b.rank != 1 && b.rank != 2) || a.dims[1] != b.dims[0])
            throw std::logic_error("matmul shape mismatch");
        auto result = vector_shape(a.dims[0]);
        if (b.rank == 2) result.push(b.dims[1]);
        return result;
    }
    if (op == Operation::dot) {
        if (!(a == b)) throw std::logic_error("dot shape mismatch");
        return {};
    }
    if (op == Operation::outer) return append(a, b);
    if (op == Operation::cross) {
        if (!(a == dimensions<Shape<3>>()) || !(a == b)) throw std::logic_error("cross shape mismatch");
        return a;
    }
    if (op == Operation::cofactor) {
        if (!(a == dimensions<Shape<3,3>>()) || !(a == b)) throw std::logic_error("cofactor shape mismatch");
        return a;
    }
    throw std::logic_error("not a bilinear operation");
}

// Compile-time construction limits, not kernel memory allocations.
#ifndef FEM_EXPRESSION_MAX_NODES
#define FEM_EXPRESSION_MAX_NODES 2048
#endif
inline constexpr Index max_nodes = FEM_EXPRESSION_MAX_NODES;
inline constexpr Index max_edges = 4*max_nodes;
inline constexpr Index max_inputs = 64;
inline constexpr Index max_outputs = 64;

struct GraphData {
    std::array<GraphNode, max_nodes> nodes{};
    std::array<NodeId, max_edges> edges{};
    std::array<NodeId, max_inputs> inputs{};
    Index node_count = 0, edge_count = 0, input_count = 0;

    constexpr NodeId child(NodeId id, Index i) const {
        return edges[nodes[id].first_child + i];
    }
};

class Graph;

template<class S>
struct Expression {
    using shape = S;
    static constexpr Index size = S::size;
    Graph* graph;
    NodeId id;
};

template<class T>
concept Expr = requires(T t) { typename T::shape; t.graph; t.id; };

class Graph {
    GraphData data_;
    // Derivative memoization keyed by node and input, not by nested types.
    std::array<std::array<NodeId, max_inputs>, max_nodes> derivatives_{};
    // Zero denotes a cache miss; IDs are stored offset by one.

    constexpr bool equivalent(const GraphNode& a, const GraphNode& b) const {
        return a.op == b.op && a.shape == b.shape &&
               a.left == b.left && a.right == b.right && a.axes == b.axes &&
               a.right_mask == b.right_mask && a.p == b.p && a.q == b.q &&
               a.value == b.value && a.child_count == b.child_count;
    }

public:
    constexpr const GraphData& data() const { return data_; }
    constexpr const GraphNode& node(NodeId id) const { return data_.nodes[id]; }
    constexpr bool is_zero(NodeId id) const { return node(id).op == Operation::zero; }

    constexpr NodeId insert(GraphNode n, const NodeId* children, Index count) {
        n.child_count = count;
        for (Index i = 0; i < count; ++i) n.dependencies |= node(children[i]).dependencies;
        // Structural CSE. Most comparisons end at the operation or shape.
        for (NodeId id = 0; id < data_.node_count; ++id) {
            const auto& old = node(id);
            if (!equivalent(n, old)) continue;
            bool same = true;
            for (Index i = 0; i < count; ++i)
                if (data_.child(id, i) != children[i]) { same = false; break; }
            if (same) return id;
        }
        if (data_.node_count == max_nodes || data_.edge_count + count > max_edges)
            throw std::logic_error("tensor graph capacity exceeded");
        n.first_child = data_.edge_count;
        for (Index i = 0; i < count; ++i) data_.edges[data_.edge_count++] = children[i];
        const NodeId id = data_.node_count++;
        data_.nodes[id] = n;
        return id;
    }

    constexpr NodeId insert(GraphNode n, std::initializer_list<NodeId> children = {}) {
        return insert(n, children.begin(), children.size());
    }

    constexpr NodeId zero_id(Dimensions s) { return insert({Operation::zero, s}); }

    constexpr NodeId constant_id(Dimensions s, double value) {
        if (value == 0) return zero_id(s);
        GraphNode n{Operation::constant, s};
        n.value = value;
        return insert(n);
    }

    template<class S = Shape<>>
    constexpr Expression<S> constant(double value) {
        return {this, constant_id(dimensions<S>(), value)};
    }

    template<class S>
    constexpr Expression<S> variable() {
        if (data_.input_count == max_inputs) throw std::logic_error("too many inputs");
        GraphNode n{Operation::variable, dimensions<S>()};
        n.p = data_.input_count;
        n.dependencies = std::uint64_t{1} << n.p;
        auto id = insert(n);
        data_.inputs[data_.input_count++] = id;
        return {this, id};
    }

    template<Index... D>
    constexpr auto variable() { return variable<Shape<D...>>(); }

    template<Index N>
    constexpr Expression<Shape<N,N>> identity() {
        return {this, insert({Operation::identity, dimensions<Shape<N,N>>()})};
    }

    constexpr NodeId add(NodeId a, NodeId b) {
        if (!(node(a).shape == node(b).shape)) throw std::logic_error("add shape mismatch");
        if (is_zero(a)) return b;
        if (is_zero(b)) return a;
        return insert({Operation::add, node(a).shape}, {a,b});
    }

    constexpr NodeId negate(NodeId a) {
        if (is_zero(a)) return a;
        if (node(a).op == Operation::negate) return data_.child(a,0);
        return insert({Operation::negate, node(a).shape}, {a});
    }

    constexpr NodeId bilinear(Operation op, NodeId a, NodeId b, Dimensions left,
                              Dimensions right, Dimensions axes = {}, Index right_mask = 0) {
        const auto shape = append(bilinear_shape(op, left, right), axes);
        if (is_zero(a) || is_zero(b)) return zero_id(shape);
        Dimensions la = left, ra = right;
        for (Index i = 0; i < axes.rank; ++i) {
            if (right_mask & (Index{1} << i)) ra.push(axes.dims[i]);
            else la.push(axes.dims[i]);
        }
        if (!(node(a).shape == la) || !(node(b).shape == ra)) throw std::logic_error("bilinear derivative shape mismatch");
        GraphNode n{op, shape};
        n.left = left;
        n.right = right;
        n.axes = axes;
        n.right_mask = right_mask;
        return insert(n, {a,b});
    }

    constexpr NodeId bilinear(Operation op, NodeId a, NodeId b) {
        return bilinear(op,a,b,node(a).shape,node(b).shape);
    }

    constexpr NodeId unary(Operation op, NodeId a, Dimensions shape, Index p = 0, Index q = 0) {
        GraphNode n{op, shape};
        n.p = p; n.q = q;
        return insert(n, {a});
    }

    constexpr NodeId reshape(NodeId a, Dimensions s) {
        if (node(a).shape.size() != s.size()) throw std::logic_error("reshape size mismatch");
        if (is_zero(a)) return zero_id(s);
        if (node(a).shape == s) return a;
        return unary(Operation::reshape,a,s);
    }

    constexpr NodeId slice(NodeId a, Dimensions s, Index start) {
        if (start + s.size() > node(a).shape.size()) throw std::logic_error("slice out of range");
        if (is_zero(a)) return zero_id(s);
        return unary(Operation::slice,a,s,start);
    }

    constexpr NodeId structural(Operation op, NodeId a, Dimensions s, Index p = 0, Index q = 0) {
        if (is_zero(a)) return zero_id(s);
        return unary(op,a,s,p,q);
    }

    constexpr NodeId join(Operation op, const NodeId* children, Index count, Index axis = 0) {
        if (count == 0) throw std::logic_error("empty tensor join");
        auto s = node(children[0]).shape;
        bool all_zero = true;
        if (op == Operation::stack) {
            for (Index i = 0; i < count; ++i) {
                if (!(node(children[i]).shape == s)) throw std::logic_error("stack shape mismatch");
                all_zero &= is_zero(children[i]);
            }
            s = append(vector_shape(count),s);
        } else {
            if (axis >= s.rank) throw std::logic_error("invalid concatenation axis");
            s.dims[axis] = 0;
            for (Index i = 0; i < count; ++i) {
                const auto t = node(children[i]).shape;
                if (s.rank != t.rank) throw std::logic_error("concat rank mismatch");
                for (Index j = 0; j < s.rank; ++j)
                    if (j != axis && s.dims[j] != t.dims[j]) throw std::logic_error("concat shape mismatch");
                s.dims[axis] += t.dims[axis];
                all_zero &= is_zero(children[i]);
            }
        }
        if (all_zero) return zero_id(s);
        GraphNode n{op,s};
        n.p = axis;
        return insert(n,children,count);
    }

    constexpr NodeId differentiate(NodeId id, NodeId v) {
        if (node(v).op != Operation::variable) throw std::logic_error("differentiate with respect to a variable");
        const auto input = node(v).p;
        if (auto cached = derivatives_[id][input]) return cached-1;
        const auto n = node(id);
        const auto var_shape = node(v).shape;
        const auto result_shape = append(n.shape, var_shape);
        NodeId result;
        if (!(n.dependencies & (std::uint64_t{1} << input))) {
            result = zero_id(result_shape);
        } else if (id == v) {
            GraphNode unit{Operation::unit_derivative,result_shape};
            unit.p = var_shape.size();
            result = insert(unit);
        } else {
            result = differentiate_node(id,v);
        }
        derivatives_[id][input] = result+1;
        return result;
    }

private:
    constexpr NodeId differentiate_node(NodeId id, NodeId v) {
        const auto n = node(id);
        const auto vs = node(v).shape;
        const auto result = append(n.shape,vs);
        const auto child = [&](Index i) { return data_.child(id,i); };
        const auto d = [&](Index i) { return differentiate(child(i),v); };

        if (is_bilinear(n.op)) {
            const auto a = child(0), b = child(1);
            const auto axes = append(n.axes,vs);
            Index right_mask = n.right_mask;
            for (Index i = n.axes.rank; i < axes.rank; ++i) right_mask |= Index{1} << i;
            return add(bilinear(n.op,d(0),b,n.left,n.right,axes,n.right_mask),
                       bilinear(n.op,a,d(1),n.left,n.right,axes,right_mask));
        }

        switch (n.op) {
        case Operation::add: return add(d(0),d(1));
        case Operation::negate: return negate(d(0));
        case Operation::reshape: return reshape(d(0),result);
        case Operation::slice: return slice(d(0),result,n.p*vs.size());
        case Operation::swap_axes: return structural(n.op,d(0),result,n.p,n.q);
        case Operation::diagonal: case Operation::symmetric:
            return structural(n.op,d(0),result,n.p,n.q);
        case Operation::stack: case Operation::concatenate: {
            // Local temporary only during compile time, no per-kernel allocation.
            std::array<NodeId,max_edges> args{};
            for (Index i = 0; i < n.child_count; ++i) args[i] = d(i);
            return join(n.op,args.data(),n.child_count,n.p);
        }
        case Operation::inverse: {
            const auto s = n.shape;
            Index right = (Index{1} << vs.rank) - 1;
            auto left = bilinear(Operation::matmul,id,d(0),s,s,vs,right);
            return negate(bilinear(Operation::matmul,left,id,s,s,vs,0));
        }
        case Operation::determinant: {
            auto a = child(0);
            auto cof = bilinear(Operation::cofactor,a,a);
            auto s = node(a).shape;
            return bilinear(Operation::dot,cof,d(0),s,s,vs,(Index{1} << vs.rank)-1);
        }
        default: break;
        }

        // Scalar chain rule; the gradient/Hessian axes belong to da.
        const auto a = child(0);
        NodeId factor;
        const auto c = [&](double x) { return constant_id({},x); };
        const auto scalar = [&](Operation op, NodeId arg, Index p = 0) { return unary(op,arg,{},p); };
        const auto mul = [&](NodeId x, NodeId y) { return bilinear(Operation::hadamard,x,y); };
        switch (n.op) {
        case Operation::reciprocal: factor = negate(mul(id,id)); break;
        case Operation::sin: factor = scalar(Operation::cos,a); break;
        case Operation::cos: factor = negate(scalar(Operation::sin,a)); break;
        case Operation::exp: factor = id; break;
        case Operation::sqrt: factor = mul(c(0.5),scalar(Operation::reciprocal,id)); break;
        case Operation::sinc2: case Operation::cosc2:
            if (n.p >= 2) throw std::logic_error("rotation derivatives above order two are not implemented");
            factor = scalar(n.op,a,n.p+1); break;
        default: throw std::logic_error("missing tensor derivative rule");
        }
        return bilinear(Operation::hadamard,factor,d(0),{}, {},vs,(Index{1} << vs.rank)-1);
    }
};

} // namespace fem::tensor_expression
