#pragma once

#include "../../../quantity.h"

namespace fem::kinematics::detail {

// Outer is already evaluated at inner.value. Values do not have to use the
// same representation as their derivative coordinates.
template<class Outer, class Inner, class Result>
void compose(const Outer& outer, const Inner& inner, Result& out) {
    static_assert(Outer::inputs == Inner::components);
    static_assert(Outer::components == Result::components);
    static_assert(Inner::inputs == Result::inputs);
    static_assert(Outer::order == Inner::order && Inner::order == Result::order);

    out.value = outer.value;
    if constexpr (Result::has_jacobian)
        out.gradient.noalias() = outer.gradient * inner.gradient;
    if constexpr (Result::has_hessian) {
        for (Index i = 0; i < Result::components; ++i) {
            out.hessian[i].noalias() =
                inner.gradient.transpose() * outer.hessian[i] * inner.gradient;
            for (Index j = 0; j < Inner::components; ++j)
                out.hessian[i].noalias() += outer.gradient(i,j) * inner.hessian[j];
        }
    }
}

// Fixed linear maps (basis changes, component scales and MITC interpolation)
// need no intermediate Hessians. The caller supplies the mapped physical value.
template<class Result, class Input, class Derived>
void linear_derivatives(Result& out, const Input& in,
                        const Eigen::MatrixBase<Derived>& A) {
    static_assert(Result::inputs == Input::inputs && Result::order == Input::order);
    if constexpr (Result::has_jacobian) out.gradient.noalias() = A * in.gradient;
    if constexpr (Result::has_hessian) {
        for (Index i = 0; i < Result::components; ++i) {
            out.hessian[i].setZero();
            for (Index j = 0; j < Input::components; ++j)
                if (A(i,j) != Precision(0))
                    out.hessian[i].noalias() += A(i,j) * in.hessian[j];
        }
    }
}

} // namespace fem::kinematics::detail
