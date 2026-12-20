#pragma once
// Definitions of ScalarFunction. Included from ops.inl, after Graph is
// complete.

namespace fem::tensor_expression {

/**
 * @brief Inserts f(a) with default parameters.
 *
 * @param graph  Graph to insert into.
 * @param a      Scalar argument.
 * @return       Node id of f(a).
 */
template<class Derived>
constexpr NodeId ScalarFunction<Derived>::make(Graph& graph, NodeId a) {
    // Unparametrized function
    return insert(graph, a, Derived{});
}

/**
 * @brief Typed frontend of f(a).
 *
 * @param a           Scalar expression.
 * @param parameters  Parameters of the function (e.g. the order of Sinc2).
 * @return            Expression of f(a).
 */
template<class Derived>
template<Expr A, class... Parameters>
constexpr auto ScalarFunction<Derived>::expression(A a, Parameters... parameters) {
    // Only scalar arguments
    static_assert(A::shape::rank == 0);

    return Expression<Shape<>>{a.graph, Derived::make(*a.graph, a.id, parameters...)};
}

/**
 * @brief Inserts a function node.
 *
 * Function nodes are never folded at graph level: f(0) is in general not
 * zero, and constant operands are folded later by the sparse builder where
 * this is possible.
 *
 * @param graph  Graph to insert into.
 * @param a      Scalar argument.
 * @param op     Function object (including parameters).
 * @return       Node id of f(a).
 */
template<class Derived>
constexpr NodeId ScalarFunction<Derived>::insert(Graph& graph, NodeId a, const Derived& op) {
    // Only scalar arguments
    if (graph.node(a).shape.rank != 0) throw std::logic_error("scalar function requires a scalar argument");

    return graph.insert(op, Dimensions{}, {a});
}

/**
 * @brief Forward derivative of f(a) (chain rule).
 *
 * d f(a) / dv = f'(a) * da/dv. f'(a) is a scalar, da/dv has the shape of the
 * variable. The product is a Hadamard product whose derivative axes all belong
 * to the right operand, so it scales every coefficient of da/dv.
 *
 * @param graph     Graph that owns the node.
 * @param self      This node f(a).
 * @param variable  Differentiation variable.
 * @return          Node id of the derivative.
 */
template<class Derived>
constexpr NodeId ScalarFunction<Derived>::differentiate(Graph& graph, NodeId self, NodeId variable) const {
    // Argument and variable shape
    const auto a  = graph.child(self, 0);
    const auto vs = graph.node(variable).shape;

    // f'(a) as a graph expression
    const NodeId factor = static_cast<const Derived&>(*this).factor(graph, self, a);

    // All variable axes belong to the right operand da/dv
    return Hadamard::make(graph, factor, graph.differentiate(a, variable), {}, {}, vs, (Index{1} << vs.rank) - 1);
}

/**
 * @brief Reverse rule of f(a): abar += bar * f'(a).
 *
 * @param adjoints  Reverse pass state.
 * @param self      This node f(a).
 * @param bar       Adjoint of this node (scalar).
 */
template<class Derived>
constexpr void ScalarFunction<Derived>::pullback(Adjoints& adjoints, NodeId self, NodeId bar) const {
    auto& graph = adjoints.graph();

    // Argument
    const auto a = graph.child(self, 0);

    // Scaled adjoint
    adjoints.accumulate(a, Hadamard::make(graph, bar, static_cast<const Derived&>(*this).factor(graph, self, a)));
}

/**
 * @brief Numerical evaluation of f.
 *
 * @param in   Argument value.
 * @param out  Receives f(in[0]).
 */
template<class Derived>
#if defined(__GNUC__) || defined(__clang__)
[[gnu::always_inline]]
#endif
inline void ScalarFunction<Derived>::evaluate(const double* in, double* out) const {
    // Single value
    out[0] = static_cast<const Derived&>(*this).value(in[0]);
}

} // namespace fem::tensor_expression
