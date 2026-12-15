#pragma once
#include "../core/shape.h"
#include <array>
namespace fem::expression {
template<class S, class Scalar = double> struct Tensor {
    using shape = S;
    std::array<Scalar,S::size> values{};
    constexpr Scalar& operator[](Index i) { return values[i]; }
    constexpr const Scalar& operator[](Index i) const { return values[i]; }
    constexpr Scalar& operator()(Index i, Index j) requires(S::rank==2) { return values[i*S::dims[1]+j]; }
    constexpr const Scalar& operator()(Index i, Index j) const requires(S::rank==2) { return values[i*S::dims[1]+j]; }
};
}
