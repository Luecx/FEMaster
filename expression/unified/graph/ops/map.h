#pragma once
#include "stack.h"
namespace fem::tensor_expression {
// Build one tensor from compile-time indexed expressions of equal shape.
template<Index N,class F>
constexpr auto map(F f) {
    static_assert(N>0);
    return [&]<Index... I>(std::index_sequence<I...>) {
        return stack(f.template operator()<I>()...);
    }(std::make_index_sequence<N>{});
}
}
