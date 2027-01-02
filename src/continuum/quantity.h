#pragma once

#include "../core/types_eig.h"
#include <array>
#include <type_traits>
#include <utility>

namespace fem {

// An evaluated map R^N -> R^M. Storage is the raw Eigen vector or tensor, not a physical wrapper.
// Derivative rows use the concrete quantity's documented coordinates.
template<int M, int N = 0, int Order = 0, class Storage = StaticVector<M>>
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

    Storage value;
    std::conditional_t<has_jacobian, StaticMatrix<M,N>, Empty> gradient;
    std::conditional_t<has_hessian, std::array<StaticMatrix<N,N>,M>, Empty> hessian;

    // Explicit construction of a constant map: no uninitialized derivatives.
    Quantity() = default;
    explicit Quantity(Storage v) : value(std::move(v)) { zero_derivatives(); }

    void zero_derivatives() {
        if constexpr (has_jacobian) gradient.setZero();
        if constexpr (has_hessian)
            for (auto& h : hessian) h.setZero();
    }

    // Vector-valued quantities can accumulate fixed linear maps in place.
    void set_zero() requires(std::is_same_v<Storage,StaticVector<M>>) {
        value.setZero();
        zero_derivatives();
    }

    template<int K, class Derived>
    void add_transformed(const Eigen::MatrixBase<Derived>& A,
                         const Quantity<K,N,Order>& other)
        requires(std::is_same_v<Storage,StaticVector<M>>) {
        value.noalias() += A * other.value;
        if constexpr (has_jacobian) gradient.noalias() += A * other.gradient;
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

} // namespace fem
