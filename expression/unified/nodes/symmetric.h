#pragma once
#include "zero.h"

namespace fem::tensor_expression {

// Construct a symmetric tensor by mirroring the upper triangle.
// Trailing axes (including derivatives) are copied without permutation.
template<class A>
struct Symmetric : Node<typename A::shape, A> {
    using S = typename A::shape;
    static_assert(S::rank >= 2 && S::dims[0] == S::dims[1]);
    static constexpr Index n = S::dims[0];
    static constexpr Index trailing = S::size / (n * n);

    static constexpr auto eval(const Tensor<S>& a) {
        Tensor<S> result = a;
        for (Index i = 0; i < n; ++i) {
            for (Index j = 0; j < i; ++j) {
                for (Index d = 0; d < trailing; ++d) {
                    result[(i*n+j)*trailing+d] = a[(j*n+i)*trailing+d];
                }
            }
        }
        return result;
    }

    template<class V>
    static constexpr auto diff(V v) {
        auto da = derivative(A{}, v);
        if constexpr (is_zero<decltype(da)>) {
            return da;
        } else {
            return Symmetric<decltype(da)>{};
        }
    }
};

template<Expr A>
constexpr auto symmetric(A a) {
    static_assert(A::shape::rank == 2);
    static_assert(A::shape::dims[0] == A::shape::dims[1]);
    if constexpr (is_zero<A>) {
        return a;
    } else {
        return Symmetric<A>{};
    }
}

} // namespace fem::tensor_expression
