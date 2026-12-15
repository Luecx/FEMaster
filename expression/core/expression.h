#pragma once
#include "shape.h"
#include <concepts>
namespace fem::expression {
template<class Derived, class S> struct Expression {
    using shape = S;
    static constexpr Index size = S::size;
};
template<class T> concept Expr = requires { typename T::shape; } && std::derived_from<T, Expression<T, typename T::shape>>;
}
