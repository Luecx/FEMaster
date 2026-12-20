#pragma once
#include "../../../expression.h"
#include "../../../operations/normalized.h"

namespace unified_shell::complete {
using namespace fem::tensor_expression;

inline constexpr auto reference_director=[](Graph& g) {
    auto X=g.variable<4,3>();
    auto nr=g.variable<4>(),ns=g.variable<4>();
    return outputs(normalized(cross(transpose(X)*nr,transpose(X)*ns)));
};
}
