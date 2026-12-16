#pragma once
#include "zero.h"

namespace fem::tensor_expression {

template<class S, Index First, Index Second>
struct SwappedShape {
    static_assert(First < S::rank && Second < S::rank);

    template<Index... I>
    static auto make(std::index_sequence<I...>)
        -> Shape<S::dims[I == First ? Second : I == Second ? First : I]...>;

    using type = decltype(make(std::make_index_sequence<S::rank>{}));
};

template<Index First, Index Second, class A>
struct SwapAxes : Node<typename SwappedShape<typename A::shape, First, Second>::type, A> {
    using InputShape = typename A::shape;
    using OutputShape = typename SwappedShape<InputShape, First, Second>::type;

    static constexpr auto eval(const Tensor<InputShape>& a) {
        Tensor<OutputShape> result;
        for (Index i = 0; i < OutputShape::size; ++i) {
            // Decode the output index, swap the axes, encode the input index.
            auto remaining = i;
            std::array<Index, OutputShape::rank> coordinates{};
            for (Index axis = OutputShape::rank; axis-- > 0;) {
                coordinates[axis] = remaining % OutputShape::dims[axis];
                remaining /= OutputShape::dims[axis];
            }
            std::swap(coordinates[First], coordinates[Second]);
            Index source = 0;
            for (Index axis = 0; axis < InputShape::rank; ++axis) {
                source = source * InputShape::dims[axis] + coordinates[axis];
            }
            result[i] = a[source];
        }
        return result;
    }

    template<class V>
    static constexpr auto diff(V v) {
        auto da = derivative(A{}, v);
        using S = append_shape<OutputShape, typename V::shape>;
        if constexpr (is_zero<decltype(da)>) {
            return zero<S>();
        } else {
            return SwapAxes<First, Second, decltype(da)>{};
        }
    }
};

template<Index First, Index Second, Expr A>
constexpr auto swap_axes(A) {
    using S = typename SwappedShape<typename A::shape, First, Second>::type;
    if constexpr (is_zero<A>) {
        return zero<S>();
    } else {
        return SwapAxes<First, Second, A>{};
    }
}

template<Expr A>
constexpr auto transpose(A a) {
    static_assert(A::shape::rank == 2);
    return swap_axes<0, 1>(a);
}

} // namespace fem::tensor_expression
