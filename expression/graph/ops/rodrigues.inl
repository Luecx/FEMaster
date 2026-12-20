#pragma once
// Definitions of Rodrigues. Included from ops.inl, after Graph is complete.

namespace fem::tensor_expression {

/**
 * @brief Inserts a Rodrigues coefficient of a given derivative order.
 *
 * @param graph  Graph to insert into.
 * @param a      Scalar argument x = theta . theta.
 * @param order  Derivative order with respect to x.
 * @return       Node id of the coefficient.
 */
template<class Derived, bool Sinc>
constexpr NodeId Rodrigues<Derived, Sinc>::make(Graph& graph, NodeId a, Index order) {
    // Parametrized function node
    Derived op{};
    op.order = order;
    return ScalarFunction<Derived>::insert(graph, a, op);
}

/**
 * @brief Derivative factor of a Rodrigues coefficient.
 *
 * The derivative of order k is the coefficient of order k + 1, evaluated with
 * the same argument. The numerical kernel supports orders up to two.
 *
 * @param graph  Graph that owns the node.
 * @param self   This node (unused).
 * @param a      Argument node.
 * @return       Node id of the coefficient of order + 1.
 */
template<class Derived, bool Sinc>
constexpr NodeId Rodrigues<Derived, Sinc>::factor(Graph& graph, NodeId self, NodeId a) const {
    (void) self;

    // rodrigues_coefficient is implemented up to order two
    if (order >= 2) throw std::logic_error("rotation derivatives above order two are not implemented");

    return Derived::make(graph, a, order + 1);
}

/**
 * @brief Emits the coefficient into a scalar graph.
 *
 * The scalar node stores the order, the generated source calls
 * rodrigues_coefficient<Sinc, order>.
 *
 * @param scalar  Scalar graph of the lowering.
 * @param a       Scalar node of the argument.
 * @return        Scalar node of the coefficient.
 */
template<class Derived, bool Sinc>
template<class Scalar>
Index Rodrigues<Derived, Sinc>::scalar(Scalar& scalar, Index a) const {
    // Order is the second operand slot of the scalar node
    return scalar.make(Sinc ? Scalar::Op::sinc2 : Scalar::Op::cosc2, a, order);
}

/**
 * @brief Numerical value of the coefficient.
 *
 * The order is a node parameter. In the Kernel the operation object is a
 * compile-time constant, so the switch below is resolved by the optimizer.
 *
 * @param x  Argument theta . theta.
 * @return   Coefficient of the stored order.
 */
template<class Derived, bool Sinc>
double Rodrigues<Derived, Sinc>::value(double x) const {
    // Dispatch to the order specific implementation
    switch (order) {
        case 0:  return rodrigues_coefficient<Sinc, 0>(x);
        case 1:  return rodrigues_coefficient<Sinc, 1>(x);
        case 2:  return rodrigues_coefficient<Sinc, 2>(x);
        default: throw std::logic_error("rotation derivatives above order two are not implemented");
    }
}

} // namespace fem::tensor_expression
