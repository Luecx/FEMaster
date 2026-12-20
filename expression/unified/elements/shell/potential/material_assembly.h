#pragma once
#include "../../../expression.h"

namespace unified_shell {
using namespace fem::tensor_expression;

inline constexpr auto material_assembly=[](Graph& g) {
    auto B=g.variable<8,24>();
    auto C=g.variable<8,8>();
    auto S=g.variable<8>();
    auto w=g.variable<>();
    auto f=w*(transpose(B)*S);
    auto K=symmetric(w*symmetric(transpose(B)*(C*B)));
    return outputs(f,K);
};
}
