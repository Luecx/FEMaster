#pragma once

#include "../core/types_eig.h"
#include <array>

namespace fem::kinematics {

// An evaluated R^N -> R^M map. All derivatives refer to the same ordered
// independent coordinates. Construction of a concrete quantity fills its data.
template<int M, int N>
struct KinematicQuantity {
    static constexpr int components = M;
    static constexpr int inputs = N;

    StaticVector<M> value;
    StaticMatrix<M,N> jacobian;
    std::array<StaticMatrix<N,N>,M> hessian;

    void set_zero() {
        value.setZero();
        jacobian.setZero();
        for (auto& h : hessian) h.setZero();
    }

    void scale(Precision factor) {
        value *= factor;
        jacobian *= factor;
        for (auto& h : hessian) h *= factor;
    }

    template<int K>
    void set_block(Index offset, const KinematicQuantity<K,N>& other) {
        value.template segment<K>(offset) = other.value;
        jacobian.template middleRows<K>(offset) = other.jacobian;
        for (Index i = 0; i < K; ++i) hessian[offset+i] = other.hessian[i];
    }

    // Accumulate a fixed linear map, e.g. MITC or a reference basis change.
    // Destination and source must not alias.
    template<int K, class Derived>
    void add_transformed(const Eigen::MatrixBase<Derived>& A,
                         const KinematicQuantity<K,N>& other) {
        value.noalias() += A * other.value;
        jacobian.noalias() += A * other.jacobian;
        for (Index i = 0; i < M; ++i)
            for (Index j = 0; j < K; ++j)
                if (A(i,j) != Precision(0))
                    hessian[i].noalias() += A(i,j) * other.hessian[j];
    }

    // Accumulate a scalar quantity into a single output component.
    void add_component(Index i, Precision w, const KinematicQuantity<1,N>& q) {
        if (w == Precision(0)) return;
        value(i) += w * q.value(0);
        jacobian.row(i).noalias() += w * q.jacobian.row(0);
        hessian[i].noalias() += w * q.hessian[0];
    }

    template<class Derived>
    void add_weighted_hessian(StaticMatrix<N,N>& target,
                              const Eigen::MatrixBase<Derived>& weights) const {
        for (Index i = 0; i < M; ++i)
            target.noalias() += weights(i) * hessian[i];
    }
};

} // namespace fem::kinematics
