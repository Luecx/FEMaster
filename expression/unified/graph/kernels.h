#pragma once
#include "graph.h"
#include "rotation.h"
#include <cmath>

namespace fem::tensor_expression::detail {

// Original bilinear contraction. Derivative components are just additional axes;
// the contraction itself is the same for primal values and all derivatives.
template<Operation Op, Dimensions A, Dimensions B, class Left, class Right, class Write>
inline void contract(Left a, Right b, Write out) {
    constexpr auto C = bilinear_shape(Op,A,B);
    if constexpr (Op == Operation::hadamard) {
        for (Index i = 0; i < C.size(); ++i)
            out(i,a(A.rank ? i : 0)*b(B.rank ? i : 0));
    } else if constexpr (Op == Operation::matmul) {
        constexpr Index inner = A.dims[1], cols = B.size()/inner;
        for (Index i = 0; i < A.dims[0]; ++i)
            for (Index j = 0; j < cols; ++j) {
                double sum = 0;
                for (Index k = 0; k < inner; ++k)
                    sum += a(i*inner+k)*b(k*cols+j);
                out(i*cols+j,sum);
            }
    } else if constexpr (Op == Operation::dot) {
        double sum = 0;
        for (Index i = 0; i < A.size(); ++i) sum += a(i)*b(i);
        out(0,sum);
    } else if constexpr (Op == Operation::outer) {
        for (Index i = 0; i < A.size(); ++i)
            for (Index j = 0; j < B.size(); ++j) out(i*B.size()+j,a(i)*b(j));
    } else if constexpr (Op == Operation::cross) {
        out(0,a(1)*b(2)-a(2)*b(1));
        out(1,a(2)*b(0)-a(0)*b(2));
        out(2,a(0)*b(1)-a(1)*b(0));
    } else if constexpr (Op == Operation::cofactor) {
        // Each row is the cross product of the other two rows.
        // This is a bilinear map, so the usual product rule applies.
        for (Index i = 0; i < 3; ++i) {
            const Index j = 3*((i+1)%3), k = 3*((i+2)%3);
            out(3*i,  a(j+1)*b(k+2)-a(j+2)*b(k+1));
            out(3*i+1,a(j+2)*b(k)-a(j)*b(k+2));
            out(3*i+2,a(j)*b(k+1)-a(j+1)*b(k));
        }
    }
}

template<GraphNode N>
constexpr Index stride(bool right) {
    Index result = 1;
    for (Index i = 0; i < N.axes.rank; ++i)
        if (bool(N.right_mask & (Index{1}<<i)) == right) result *= N.axes.dims[i];
    return result;
}

template<GraphNode N>
inline void evaluate_bilinear(const double* a, const double* b, double* out) {
    constexpr Index left_stride = stride<N>(false), right_stride = stride<N>(true);
    for (Index d = 0; d < N.axes.size(); ++d) {
        // Flattened derivative coordinate -> coordinate in each operand.
        Index left = 0, right = 0, remaining = d;
        Index lscale = 1, rscale = 1;
        for (Index i = N.axes.rank; i-- > 0;) {
            const Index coord = remaining % N.axes.dims[i];
            remaining /= N.axes.dims[i];
            if (N.right_mask & (Index{1}<<i)) {
                right += coord*rscale; rscale *= N.axes.dims[i];
            } else {
                left += coord*lscale; lscale *= N.axes.dims[i];
            }
        }
        contract<N.op,N.left,N.right>(
            [&](Index i) { return a[i*left_stride+left]; },
            [&](Index i) { return b[i*right_stride+right]; },
            [&](Index i, double v) { out[i*N.axes.size()+d] = v; });
    }
}

inline std::array<double,9> cofactors(const double* a) {
    std::array<double,9> c{};
    contract<Operation::cofactor,dimensions<Shape<3,3>>(),dimensions<Shape<3,3>>()>(
        [&](Index i){return a[i];},[&](Index i){return a[i];},[&](Index i,double v){c[i]=v;});
    return c;
}

inline double determinant3(const double* a, const std::array<double,9>& c) {
    return a[0]*c[0]+a[1]*c[1]+a[2]*c[2];
}

} // namespace fem::tensor_expression::detail
