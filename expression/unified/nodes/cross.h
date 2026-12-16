#pragma once
#include "../core/bilinear.h"

namespace fem::tensor_expression {

struct CrossOp {
    using lhs = Shape<3>;
    using rhs = Shape<3>;
    using output = Shape<3>;

    template<class Left, class Right, class Write>
    static constexpr void apply(Left a, Right b, Write out) {
        out(0, a(1)*b(2) - a(2)*b(1));
        out(1, a(2)*b(0) - a(0)*b(2));
        out(2, a(0)*b(1) - a(1)*b(0));
    }
};

template<Expr A, Expr B>
constexpr auto cross(A a, B b) {
    static_assert(std::same_as<typename A::shape, Shape<3>>);
    static_assert(std::same_as<typename B::shape, Shape<3>>);
    return bilinear<CrossOp>(a, b);
}

} // namespace fem::tensor_expression
