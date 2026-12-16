#pragma once
#include "graph.h"

namespace fem::tensor_expression::detail {

// Local contraction structure only: enumerate the terms of one output entry.
// The same rule is used for primal tensors and appended derivative axes.
constexpr Index contraction_width(const GraphNode& n) {
    if (n.op == Operation::matmul) return n.left.dims[1];
    if (n.op == Operation::dot) return n.left.size();
    if (n.op == Operation::cross || n.op == Operation::cofactor || n.op == Operation::add) return 2;
    return 1;
}

template<class Visit>
constexpr void contraction_terms(Operation op, const Dimensions& a, const Dimensions& b, Index i, Visit visit) {
    switch (op) {
    case Operation::hadamard:
        visit(a.rank ? i : 0,b.rank ? i : 0,1.); break;
    case Operation::matmul: {
        const Index inner=a.dims[1],cols=b.size()/inner;
        for (Index k=0;k<inner;++k) visit((i/cols)*inner+k,k*cols+i%cols,1.);
        break;
    }
    case Operation::dot:
        for (Index k=0;k<a.size();++k) visit(k,k,1.);
        break;
    case Operation::outer:
        visit(i/b.size(),i%b.size(),1.); break;
    case Operation::cross: {
        const Index j=(i+1)%3,k=(i+2)%3;
        visit(j,k,1.);visit(k,j,-1.);break;
    }
    case Operation::cofactor: {
        const Index row=i/3,col=i%3;
        const Index j=3*((row+1)%3),k=3*((row+2)%3);
        const Index c1=(col+1)%3,c2=(col+2)%3;
        visit(j+c1,k+c2,1.);visit(j+c2,k+c1,-1.);break;
    }
    default: throw std::logic_error("not a contraction");
    }
}

struct OperandIndices {
    Index left=0,right=0,left_stride=1,right_stride=1;
};

constexpr OperandIndices operand_indices(const GraphNode& n, Index derivative) {
    OperandIndices result;
    for (Index i=n.axes.rank;i-- > 0;) {
        const Index coordinate=derivative%n.axes.dims[i];
        derivative/=n.axes.dims[i];
        if (n.right_mask & (Index{1}<<i)) {
            result.right+=coordinate*result.right_stride;
            result.right_stride*=n.axes.dims[i];
        } else {
            result.left+=coordinate*result.left_stride;
            result.left_stride*=n.axes.dims[i];
        }
    }
    return result;
}

} // namespace fem::tensor_expression::detail
