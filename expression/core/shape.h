#pragma once
#include <array>
#include <cstddef>
#include <type_traits>
namespace fem::expression {
using Index = std::size_t;
template<Index... D> struct Shape {
    static_assert(((D > 0) && ...));
    static constexpr Index rank = sizeof...(D);
    static constexpr Index size = (Index{1} * ... * D);
    static constexpr std::array<Index, rank> dims{D...};
};
template<class A, class B> struct AppendShape;
template<Index... A, Index... B> struct AppendShape<Shape<A...>, Shape<B...>> { using type = Shape<A..., B...>; };
template<class A, class B> using append_shape_t = typename AppendShape<A,B>::type;
}
