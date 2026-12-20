#pragma once
#include "bilinear.h"

namespace fem::tensor_expression {

/**
 * @brief Matrix-matrix or matrix-vector product.
 */
struct Matmul : Bilinear<Matmul> {
    constexpr bool operator==(const Matmul&) const = default;

    // (m, n) x (n) -> (m), (m, n) x (n, p) -> (m, p)
    static constexpr Dimensions shape(Dimensions left, Dimensions right);

    // c_rc = sum_k a_rk * b_kc
    template<class Visit>
    static constexpr void terms(const Dimensions& left, const Dimensions& right, Index i, Visit visit);

    // Inner dimension n terms per coefficient
    constexpr Index width() const { return left.dims[1]; }

    // abar += bar b^T (outer product for a vector b), bbar += a^T bar
    constexpr void adjoint(Adjoints& adjoints, NodeId self, NodeId bar) const;

    // Dense primal products are kept as small matrix kernels (hybrid mode)
    template<class Lowering>
    void lower(Lowering& lowering, NodeId self) const;
};

} // namespace fem::tensor_expression
