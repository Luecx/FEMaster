#pragma once
#include "primitive.h"
#include "../graph/model/expression.h"

namespace fem::tensor_expression {

/**
 * @brief Common base of scalar functions f(a) of a scalar argument a.
 *
 * All scalar functions share the chain rule. Only the factor f'(a) differs:
 *
 *     d f(a) / dv = f'(a) * da/dv,      abar += bar * f'(a)
 *
 * where f'(a) is again a graph expression (Derived::factor), so arbitrary
 * higher derivatives are available.
 *
 * Derived classes provide:
 *  - factor(graph, self, a)     node of f'(a); self is f(a) itself
 *  - value(x)                   numerical f(x)
 *
 * @tparam Derived  Concrete function (CRTP).
 */
template<class Derived>
struct ScalarFunction : Primitive<Derived> {
    constexpr bool operator==(const ScalarFunction&) const = default;

    // f(a) for a scalar node a
    static constexpr NodeId make(Graph& graph, NodeId a);

    // Typed frontend: f(a) for a scalar expression; parameters are passed to make
    template<Expr A, class... Parameters>
    static constexpr auto expression(A a, Parameters... parameters);

    // Chain rule with the factor of Derived
    constexpr NodeId differentiate(Graph& graph, NodeId self, NodeId variable) const;

    // abar += bar * f'(a)
    constexpr void pullback(Adjoints& adjoints, NodeId self, NodeId bar) const;

    // out[0] = f(in[0])
    void evaluate(const double* in, double* out) const;

protected:
    // Insert a (parametrized) function node after checking the argument
    static constexpr NodeId insert(Graph& graph, NodeId a, const Derived& op);
};

} // namespace fem::tensor_expression
