#pragma once
#include <array>
#include <cstddef>
#include <utility>

namespace fem::tensor_expression {

using Index = std::size_t;

template<Index... Dimensions>
struct Shape {
    static_assert(((Dimensions > 0) && ...));
    static constexpr Index rank = sizeof...(Dimensions);
    static constexpr Index size = (Index{1} * ... * Dimensions);
    static constexpr std::array<Index, rank> dims{Dimensions...};
};

} // namespace fem::tensor_expression
