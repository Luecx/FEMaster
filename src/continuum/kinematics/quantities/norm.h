#pragma once

#include "detail/compose.h"
#include <stdexcept>

namespace fem::kinematics {

template<int N = 3, int Order = 0>
struct Norm : Quantity<1,N,Order> {
    using Base = Quantity<1,N,Order>;

    explicit Norm(const Vec3& x) requires(N == 3)
        : Norm(independent(x)) {}

private:
    static Quantity<3,3,Order> independent(const Vec3& x) {
        Quantity<3,3,Order> q(x);
        if constexpr (Base::has_jacobian) q.gradient.setIdentity();
        return q;
    }

public:
    template<class Input>
    explicit Norm(const Input& x) {
        static_assert(Input::components == 3 && Input::inputs == N && Input::order == Order);
        Quantity<1,3,Order> local;
        const Precision r = x.value.norm();
        local.value(0) = r;
        if constexpr (Base::has_jacobian) {
            if (!(r > Precision(0))) throw std::domain_error("Norm derivative at zero");
            local.gradient = x.value.transpose() / r;
        }
        if constexpr (Base::has_hessian) {
            const Vec3 direction = x.value / r;
            local.hessian[0] = (Mat3::Identity() - direction * direction.transpose()) / r;
        }
        detail::compose(local,x,*this);
    }
};

} // namespace fem::kinematics
