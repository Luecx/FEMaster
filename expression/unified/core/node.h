#pragma once
#include <concepts>
#include <type_traits>
#include "tensor.h"

namespace fem::tensor_expression {

template<class... T>
struct List {};

template<class T>
concept Expr = requires {
    typename T::shape;
    typename T::children;
};

template<class S, class... Children>
struct Node {
    using shape = S;
    using children = List<Children...>;
    static constexpr Index size = S::size;
};

template<class F, class V>
constexpr auto derivative(F, V variable) {
    // Symbolic nodes have no instance data. Only the derivative type is needed.
    // Avoid recursively evaluating the entire symbolic tree in constexpr.
    return decltype(F::diff(variable)){};
}

} // namespace fem::tensor_expression
