#pragma once
#include "../shape.h"
#include <stdexcept>

namespace fem::tensor_expression {

class Graph;
class Adjoints;

/**
 * @brief Common base of all tensor graph operations.
 *
 * Every node of a Graph stores exactly one operation object. The operation
 * object only holds the parameters that distinguish this node from other
 * nodes of the same kind, e.g. the start index of a slice or the derivative
 * axes of a bilinear product. The operands are graph edges and the result
 * shape is stored in the node itself, so neither is part of the operation.
 *
 * All concrete operations are alternatives of OperationVariant (see ops.h).
 * Dispatch is static: std::visit selects the concrete class and ordinary name
 * lookup then finds either the hook of that class or the default defined
 * here. Virtual functions are deliberately not used. Graphs are built and
 * analysed in constant evaluation, and the resulting plan must stay a literal
 * type that can live in a constexpr variable. A variant additionally gives
 * the concrete type back at compile time, which the Kernel needs to emit the
 * numerical code of a primitive without any runtime dispatch.
 *
 * Hooks of a concrete operation (by convention, not via virtual functions):
 *  - static make(Graph&, ...)          validate operands, simplify, insert
 *  - differentiate(Graph&, self, v)    forward derivative d(self)/d(v)
 *  - pullback(Adjoints&, self, bar)    reverse rule, distributes the adjoint
 *  - width()                           max. number of terms per coefficient
 *  - sparse(Builder&, self)            coefficient structure (SparseBuilder)
 *  - lower(Lowering&, self)            scalar source lowering (ScalarLowering)
 *  - evaluate(in, out)                 numerical value (primitives, Kernel)
 *
 * Every class must provide sparse(); missing hooks there are compile errors.
 * The other hooks fall back to the defaults below.
 */
struct Operation {
    // Operations compare by their parameters only. Together with shape and
    // operands this is the key of the structural CSE in Graph::insert
    constexpr bool operator==(const Operation&) const = default;

    // Default capacity: a coefficient is a copy, a constant or one product
    constexpr Index width() const { return 1; }

    // Default derivative rule: none. Leaves never get here, because the graph
    // resolves independent nodes and the variable itself before dispatching
    constexpr NodeId differentiate(Graph& graph, NodeId self, NodeId variable) const;

    // Default reverse rule: none
    constexpr void pullback(Adjoints& adjoints, NodeId self, NodeId bar) const;

    // Default lowering: emit the sum-of-products recipes of the sparse plan
    template<class Lowering>
    void lower(Lowering& lowering, NodeId self) const;
};

} // namespace fem::tensor_expression
