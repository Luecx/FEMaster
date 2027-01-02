#pragma once

#include "../../../core/types_eig.h"
#include <array>
#include <type_traits>
#include <utility>

namespace fem::kinematics {

// An evaluated map R^N -> R^M. A physical value type may retain its existing
// storage (e.g. a Mat3 tensor); derivative rows use its documented coordinates.
template<int M, int N = 0, int Order = 0, class Value = StaticVector<M>>
struct Quantity {
    static_assert(M > 0 && N >= 0);
    static_assert(Order >= 0 && Order <= 2);
    static_assert(Order == 0 || N > 0);

    static constexpr int components = M;
    static constexpr int inputs = N;
    static constexpr int order = Order;
    static constexpr bool has_jacobian = Order >= 1;
    static constexpr bool has_hessian = Order >= 2;

    struct Empty {};

    Value value;
    std::conditional_t<has_jacobian, StaticMatrix<M,N>, Empty> jacobian;
    std::conditional_t<has_hessian, std::array<StaticMatrix<N,N>,M>, Empty> hessian;

    // Explicit construction of a constant map: no uninitialized derivatives.
    Quantity() = default;
    explicit Quantity(Value v) : value(std::move(v)) { zero_derivatives(); }

    void zero_derivatives() {
        if constexpr (has_jacobian) jacobian.setZero();
        if constexpr (has_hessian)
            for (auto& h : hessian) h.setZero();
    }

    // Vector-valued quantities can accumulate fixed linear maps in place.
    void set_zero() requires(std::is_same_v<Value,StaticVector<M>>) {
        value.setZero();
        zero_derivatives();
    }

    template<int K, class Derived>
    void add_transformed(const Eigen::MatrixBase<Derived>& A,
                         const Quantity<K,N,Order>& other)
        requires(std::is_same_v<Value,StaticVector<M>>) {
        value.noalias() += A * other.value;
        if constexpr (has_jacobian) jacobian.noalias() += A * other.jacobian;
        if constexpr (has_hessian)
            for (Index i=0;i<M;++i)
                for (Index j=0;j<K;++j)
                    if (A(i,j)!=Precision(0)) hessian[i].noalias() += A(i,j)*other.hessian[j];
    }

    template<class Derived>
    void add_weighted_hessian(StaticMatrix<N,N>& target,
                              const Eigen::MatrixBase<Derived>& weights) const
        requires(has_hessian) {
        for (Index i = 0; i < M; ++i)
            target.noalias() += weights(i) * hessian[i];
    }
};

} // namespace fem::kinematics
