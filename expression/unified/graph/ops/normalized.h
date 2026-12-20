#pragma once
#include "dot.h"
#include "divide.h"
#include "sqrt.h"

namespace fem::tensor_expression {

template<Expr A> constexpr auto normalized(A a) { return a/sqrt(dot(a,a)); }
}
