#pragma once
#include "operation.h"
#include "../graph/model/expression.h"
#include "add.h"

namespace fem::tensor_expression {

/**
 * @brief Coefficient-wise negation.
 */
struct Negate : Operation {
    constexpr bool operator==(const Negate&) const = default;

    // -a, folding zero and double negation
    static constexpr NodeId make(Graph& graph, NodeId a);

    // d(-a) = -da
    constexpr NodeId differentiate(Graph& graph, NodeId self, NodeId variable) const;

    // abar += -bar
    constexpr void pullback(Adjoints& adjoints, NodeId self, NodeId bar) const;

    // c_i = -a_i
    template<class Builder>
    constexpr void sparse(Builder& builder, NodeId self) const;
};

// Frontend: -a
template<Expr A>
constexpr auto operator-(A a) {
    return Expression<typename A::shape>{a.graph, Negate::make(*a.graph, a.id)};
}

// Frontend: a - b = a + (-b)
template<Expr A, Expr B>
constexpr auto operator-(A a, B b) { return a + (-b); }

} // namespace fem::tensor_expression
