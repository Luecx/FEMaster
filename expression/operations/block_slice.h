#pragma once
#include "slice.h"
#include "stack.h"
namespace fem::tensor_expression {
template<Index R,Index C,Index Rows,Index Cols,Expr A>
constexpr auto block(A a) {
    static_assert(A::shape::rank==2 && R+Rows<=A::shape::dims[0] && C+Cols<=A::shape::dims[1]);
    return [&]<Index... I>(std::index_sequence<I...>) {
        return stack(slice<(R+I)*A::shape::dims[1]+C,Cols>(a)...);
    }(std::make_index_sequence<Rows>{});
}
}
