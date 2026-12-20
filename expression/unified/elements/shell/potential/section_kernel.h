#pragma once
#include "../../../expression.h"

namespace unified_shell {
using namespace fem::tensor_expression;

// Independent linear section potential, matching the earlier FRT benchmark.
inline constexpr auto section_kernel=[](Graph& g) {
    auto E=g.variable<8>();
    auto C=g.variable<8,8>();
    auto psi=0.5*dot(E,C*E);
    return outputs(psi,pullback(psi,E,g.constant(1.)));
};
}
