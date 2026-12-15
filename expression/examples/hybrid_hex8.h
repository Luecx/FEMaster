#pragma once
#include "factored_hex8.h"
#include "../compiler/tensor_kernel.h"
namespace brick::hybrid {
using namespace fem::expression;
using brick::X; using brick::u;
inline constexpr auto dN=variable<6,Shape<8,3>>();
inline constexpr auto J0=transpose(X)*dN;
inline constexpr auto grad=dN*inverse(J0);
inline constexpr auto F=identity<3>()+transpose(u)*grad;
inline constexpr auto detJ=determinant(J0);
using GeometryKernel=decltype(compile_tensor(inputs(X,dN),outputs(grad,detJ)));
using KinematicsKernel=decltype(compile_tensor(inputs(X,dN,u),outputs(grad,F,detJ)));
}
