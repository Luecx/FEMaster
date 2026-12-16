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

template<class A, class B>
struct AppendShape;

template<Index... A, Index... B>
struct AppendShape<Shape<A...>, Shape<B...>> {
    using type = Shape<A..., B...>;
};

template<class A, class B>
using append_shape = typename AppendShape<A, B>::type;

} // namespace fem::tensor_expression
