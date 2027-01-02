#pragma once

#include "../quantity.h"

namespace fem::kinematics::detail {

// Outer has already been evaluated at inner.value. No expression graph.
template<int M, int K, int N>
KinematicQuantity<M,N> compose(const KinematicQuantity<M,K>& outer,
                               const KinematicQuantity<K,N>& inner) {
    KinematicQuantity<M,N> out;
    out.value = outer.value;
    out.jacobian.noalias() = outer.jacobian * inner.jacobian;
    for (Index i = 0; i < M; ++i) {
        out.hessian[i].noalias() =
            inner.jacobian.transpose() * outer.hessian[i] * inner.jacobian;
        for (Index j = 0; j < K; ++j)
            out.hessian[i].noalias() += outer.jacobian(i,j) * inner.hessian[j];
    }
    return out;
}

} // namespace fem::kinematics::detail
