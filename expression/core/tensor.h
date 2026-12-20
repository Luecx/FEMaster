#pragma once
#include "shape.h"

namespace fem::tensor_expression {

template<class S>
struct Tensor {
    using shape = S;
    std::array<double, S::size> values{};

    constexpr double& operator[](Index i) { return values[i]; }
    constexpr double operator[](Index i) const { return values[i]; }

    template<class... I> requires(sizeof...(I) == S::rank)
    constexpr double& operator()(I... indices) {
        return values[linear_index(indices...)];
    }

    template<class... I> requires(sizeof...(I) == S::rank)
    constexpr double operator()(I... indices) const {
        return values[linear_index(indices...)];
    }

private:
    template<class... I>
    static constexpr Index linear_index(I... indices) {
        std::array<Index, S::rank> coordinates{Index(indices)...};
        Index result = 0;
        for (Index axis = 0; axis < S::rank; ++axis) {
            result = result * S::dims[axis] + coordinates[axis];
        }
        return result;
    }
};

} // namespace fem::tensor_expression
