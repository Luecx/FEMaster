#pragma once
#include "reshape.h"

namespace fem::tensor_expression {

template<Index Axis, class A, class B>
struct ConcatShape {
    static_assert(A::rank == B::rank && Axis < A::rank);
    static_assert([] {
        for (Index i = 0; i < A::rank; ++i) {
            if (i != Axis && A::dims[i] != B::dims[i]) return false;
        }
        return true;
    }());

    template<Index... I>
    static auto make(std::index_sequence<I...>)
        -> Shape<(I == Axis ? A::dims[I] + B::dims[I] : A::dims[I])...>;

    using type = decltype(make(std::make_index_sequence<A::rank>{}));
};

template<Index Axis, class A, class B>
struct Concat : Node<typename ConcatShape<Axis, typename A::shape, typename B::shape>::type, A, B> {
    using LeftShape = typename A::shape;
    using RightShape = typename B::shape;
    using OutputShape = typename ConcatShape<Axis, LeftShape, RightShape>::type;

    static constexpr auto eval(const Tensor<LeftShape>& a, const Tensor<RightShape>& b) {
        // Each contiguous chunk consists of all axes after the joining axis.
        constexpr Index inner = [] {
            Index count = 1;
            for (Index i = Axis + 1; i < OutputShape::rank; ++i) {
                count *= OutputShape::dims[i];
            }
            return count;
        }();
        constexpr Index left_count = LeftShape::dims[Axis] * inner;
        constexpr Index right_count = RightShape::dims[Axis] * inner;
        constexpr Index row_count = OutputShape::size / (left_count + right_count);

        Tensor<OutputShape> result;
        for (Index row = 0; row < row_count; ++row) {
            Index offset = row * (left_count + right_count);
            for (Index i = 0; i < left_count; ++i) {
                result[offset + i] = a[row * left_count + i];
            }
            for (Index i = 0; i < right_count; ++i) {
                result[offset + left_count + i] = b[row * right_count + i];
            }
        }
        return result;
    }

    template<class V>
    static constexpr auto diff(V v) {
        auto da = derivative(A{}, v);
        auto db = derivative(B{}, v);
        if constexpr (is_zero<decltype(da)> && is_zero<decltype(db)>) {
            return zero<append_shape<OutputShape, typename V::shape>>();
        } else {
            return Concat<Axis, decltype(da), decltype(db)>{};
        }
    }
};

template<Index Axis, Expr A>
constexpr auto concatenate(A a) {
    return a;
}

template<Index Axis, Expr A, Expr B, Expr... C>
constexpr auto concatenate(A, B, C... c) {
    return concatenate<Axis>(Concat<Axis, A, B>{}, c...);
}

template<Expr... A>
constexpr auto block_row(A... a) {
    return concatenate<1>(a...);
}

template<Expr... A>
constexpr auto block_matrix(A... a) {
    return concatenate<0>(a...);
}

template<Expr... A>
constexpr auto stack(A... a) {
    static_assert(((A::shape::rank == 0) && ...));
    return concatenate<0>(reshape<Shape<1>>(a)...);
}

} // namespace fem::tensor_expression
