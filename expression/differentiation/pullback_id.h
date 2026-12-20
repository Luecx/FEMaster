#pragma once
#include "../graph/model/graph.h"

namespace fem::tensor_expression {

// Reverse-mode vector-Jacobian product. The seed has the shape of the
// output. Only ancestors depending on the requested variable are visited.
// All adjoints are ordinary tensor expressions, not dense local Jacobians.
constexpr NodeId pullback_id(Graph& g,NodeId output,NodeId variable,NodeId seed) {
    if (g.node(variable).op!=Operation::variable)
        throw std::logic_error("pullback requires a variable");
    if (!(g.node(output).shape==g.node(seed).shape))
        throw std::logic_error("pullback seed shape mismatch");
    const auto mask=g.node(variable).dependencies;
    const auto depends=[&](NodeId id) { return (g.node(id).dependencies&mask)!=0; };
    if (!depends(output)) return g.zero_id(g.node(variable).shape);

    std::array<NodeId,max_nodes> adjoints;
    adjoints.fill(invalid_node);
    adjoints[output]=seed;
    const auto add=[&](NodeId id,NodeId value) {
        if (!depends(id)) return;
        auto& dst=adjoints[id];
        dst=dst==invalid_node?value:g.add(dst,value);
    };
    const auto trans=[&](NodeId id) {
        auto shape=g.node(id).shape;
        if (shape.rank!=2) throw std::logic_error("pullback transpose requires a matrix");
        std::swap(shape.dims[0],shape.dims[1]);
        return g.structural(Operation::swap_axes,id,shape,0,1);
    };
    const auto mul=[&](NodeId a,NodeId b) { return g.bilinear(Operation::matmul,a,b); };
    const auto scale=[&](NodeId a,NodeId b) { return g.bilinear(Operation::hadamard,a,b); };

    // The highest primal node is output. Newly created adjoint nodes are
    // deliberately not visited in this reverse pass.
    for (NodeId id=output+1;id-- > 0;) {
        const auto bar=adjoints[id];
        if (bar==invalid_node || id==variable) continue;
        const auto n=g.node(id);
        const auto child=[&](Index i) { return g.data().child(id,i); };
        const auto a=child(0);
        const auto as=g.node(a).shape;
        if (is_bilinear(n.op) && n.axes.rank)
            throw std::logic_error("pullback of derivative contraction not implemented");
        switch (n.op) {
        case Operation::add:
            add(a,bar);add(child(1),bar);break;
        case Operation::negate:
            add(a,g.negate(bar));break;
        case Operation::reshape:
            add(a,g.reshape(bar,as));break;
        case Operation::slice: {
            // Adjoint of a flat slice: zero-pad and restore the input shape.
            std::array<NodeId,3> parts{};
            Index count=0;
            if (n.p) parts[count++]=g.zero_id(vector_shape(n.p));
            parts[count++]=g.reshape(bar,vector_shape(n.shape.size()));
            const auto suffix=as.size()-n.p-n.shape.size();
            if (suffix) parts[count++]=g.zero_id(vector_shape(suffix));
            add(a,g.reshape(g.join(Operation::concatenate,parts.data(),count,0),as));
            break;
        }
        case Operation::swap_axes:
            add(a,g.structural(Operation::swap_axes,bar,as,n.p,n.q));break;
        case Operation::stack: {
            for (Index i=0;i<n.child_count;++i) {
                const auto c=child(i);
                if (depends(c)) add(c,g.slice(bar,g.node(c).shape,i*g.node(c).shape.size()));
            }
            break;
        }
        case Operation::concatenate: {
            // Extract each child's slice. For non-leading axes, swap the
            // joined axis to the front before extracting contiguous blocks.
            Index offset=0;
            for (Index i=0;i<n.child_count;++i) {
                const auto c=child(i);
                auto shape=g.node(c).shape;
                if (depends(c)) {
                    if (n.p==0) add(c,g.slice(bar,shape,offset));
                    else {
                        auto joined=n.shape;
                        std::swap(joined.dims[0],joined.dims[n.p]);
                        auto reordered=g.structural(Operation::swap_axes,bar,joined,0,n.p);
                        auto original=shape;
                        std::swap(shape.dims[0],shape.dims[n.p]);
                        auto part=g.slice(reordered,shape,offset);
                        add(c,g.structural(Operation::swap_axes,part,original,0,n.p));
                    }
                }
                offset+=shape.size();
            }
            break;
        }
        case Operation::matmul: {
            const auto b=child(1);
            if (depends(a)) {
                if (g.node(b).shape.rank==1) add(a,g.bilinear(Operation::outer,bar,b));
                else add(a,mul(bar,trans(b)));
            }
            if (depends(b)) add(b,mul(trans(a),bar));
            break;
        }
        case Operation::cross: {
            const auto b=child(1);
            add(a,g.bilinear(Operation::cross,b,bar));
            add(b,g.bilinear(Operation::cross,bar,a));
            break;
        }
        case Operation::dot: {
            const auto b=child(1);
            if (depends(a)) add(a,scale(bar,b));
            if (depends(b)) add(b,scale(bar,a));
            break;
        }
        case Operation::hadamard: {
            const auto b=child(1);
            const auto bs=g.node(b).shape;
            if (depends(a)) add(a,as.rank==0 && bs.rank!=0?
                g.bilinear(Operation::dot,bar,b):scale(bar,b));
            if (depends(b)) add(b,bs.rank==0 && as.rank!=0?
                g.bilinear(Operation::dot,bar,a):scale(bar,a));
            break;
        }
        case Operation::inverse:
            add(a,g.negate(mul(mul(trans(id),bar),trans(id))));break;
        case Operation::determinant:
            add(a,scale(bar,g.bilinear(Operation::cofactor,a,a)));break;
        case Operation::reciprocal:
            add(a,g.negate(scale(bar,scale(id,id))));break;
        case Operation::sin:
            add(a,scale(bar,g.unary(Operation::cos,a,{})));break;
        case Operation::cos:
            add(a,g.negate(scale(bar,g.unary(Operation::sin,a,{}))));break;
        case Operation::exp:
            add(a,scale(bar,id));break;
        case Operation::sinc2: case Operation::cosc2:
            if (n.p>=2) throw std::logic_error("rotation derivatives above order two are not implemented");
            add(a,scale(bar,g.unary(n.op,a,{},n.p+1)));break;
        case Operation::sqrt:
            add(a,scale(bar,scale(g.constant_id({},0.5),g.unary(Operation::reciprocal,id,{}))));break;
        default:
            throw std::logic_error("missing tensor pullback rule");
        }
    }
    const auto result=adjoints[variable];
    return result==invalid_node?g.zero_id(g.node(variable).shape):result;
}
} // namespace fem::tensor_expression
