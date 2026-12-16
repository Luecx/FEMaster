#pragma once
#include "reshape.h"

namespace fem::tensor_expression {

template<Index Start, Index Count, class A>
struct Slice : Node<Shape<Count>, A> {
    using InputShape = typename A::shape;
    static_assert(Start + Count <= InputShape::size);

    static constexpr auto eval(const Tensor<InputShape>& a) {
        Tensor<Shape<Count>> result;
        for (Index i = 0; i < Count; ++i) {
            result[i] = a[Start + i];
        }
        return result;
    }

    template<class V>
    static constexpr auto diff(V v) {
        using OutputShape = append_shape<Shape<Count>, typename V::shape>;
        auto da = derivative(A{}, v);
        // All derivative components of each selected entry are contiguous.
        if constexpr (is_zero<decltype(da)>) {
            return zero<OutputShape>();
        } else {
            auto selected = Slice<Start * V::size, Count * V::size, decltype(da)>{};
            return reshape<OutputShape>(selected);
        }
    }
};

template<Index Start, Index Count, Expr A>
constexpr auto slice(A) {
    static_assert(Start + Count <= A::size);
    if constexpr (is_zero<A>) {
        return zero<Shape<Count>>();
    } else {
        return Slice<Start, Count, A>{};
    }
}

template<Index I, Expr A>
constexpr auto at(A a) {
    return reshape<Shape<>>(slice<I, 1>(a));
}

} // namespace fem::tensor_expression
