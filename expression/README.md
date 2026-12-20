# Tensor expressions

Element formulations are tensor graphs, differentiated symbolically and
compiled by the C++ compiler itself: `compile(definition)` builds and analyses
the graph in constant evaluation and expands the numerical kernel from it.
Tensor copies and structural zeroes are resolved at compile time. There is no
code generator and no run-time graph interpreter.

## Layout

- `core/`: tensor shapes and values.
- `operations/`: one class per graph operation together with its typed
  frontend (see below), plus frontends composed of several nodes.
- `differentiation/`: derivatives, pullbacks and contracted Hessians.
- `graph/`: graph representation, execution plan and sparsity analysis.
- `compiler/`: `compile()` and the `Kernel` that evaluates a graph.
- `condensation/`: local equilibrium and Schur complements.
- `elements/solid/`: nonlinear C3D8 kinematics, material potential and assembly.
- `elements/shell/`: complete MITC4FRT including reference geometry, rotations,
  tying, drilling, integration and optional experimental membrane EAS4.
- `benchmark/`: stand-alone Eigen references and timings.
- `tests/`: tensor operations, differentiation and static condensation.

Include `expression.h` to define expressions. For example:

```cpp
using namespace fem::tensor_expression;
auto definition = [](Graph& g) {
    auto A = g.variable<3,3>();
    auto x = g.variable<3>();
    auto y = A*x;
    auto energy = dot(y,y);
    return outputs(y, derivative(energy,x), hessian(energy,x));
};
```

Variables and outputs are ordered by declaration and return order.
`compile(definition)` returns a `Kernel`: bind the inputs (`bind<I>`), call
`evaluate()`, then read the outputs (`get<I>`, `get_into<I>`, `add_into<I>`).
Large graphs (the shell) need larger constexpr limits and
`FEM_EXPRESSION_MAX_NODES`; see `CMakeLists.txt`.

## Operations

Every graph node holds one operation object, an alternative of
`OperationVariant` (`operations/ops.h`). The object stores only the parameters
of the node (e.g. the start of a slice or the derivative axes of a product);
operands are graph edges and the shape lives in the node. Each class bundles
everything that is specific to its operation:

- `static make(Graph&, ...)`: validate operands, fold zeros, insert the node.
- `differentiate(graph, self, variable)`: forward derivative rule.
- `pullback(adjoints, self, bar)`: reverse rule.
- `width()`: maximum number of terms per coefficient.
- `sparse(builder, self)`: coefficient structure for the sparse plan.
- `evaluate(in, out)`: numerical evaluation of nonlinear primitives.

Dispatch is static (`std::visit`), so graphs are still built and analysed in
constant evaluation. Shared behaviour sits in small CRTP bases: `Bilinear`
(product rule, derivative axes, coefficient terms), `Primitive` (dedicated
value slots, constant folding) and `ScalarFunction` (chain rule). Missing
derivative or reverse rules fall back to the defaults of `Operation`, which
report an error.

Next to each class lives its typed frontend (e.g. `operator+` next to `Add`,
`sin()` next to `Sin`). Frontends work on `Expression<Shape<...>>`, check
shapes at compile time and only call `make`. A new operation is one header
with the class and its frontend, one `.inl` with its definitions, and one
entry each in `ops.h` (including `OperationVariant`) and `ops.inl`.

## Build and benchmark

From the repository root (the default build type is Release):

```sh
cmake -S . -B build-bench
cmake --build build-bench --target expression_tests expression_solid expression_shell -j8
./build-bench/bin/expression_tests
taskset -c 0 ./build-bench/bin/expression_solid 100000
taskset -c 0 ./build-bench/bin/expression_shell 100000
```

The solid compares energy, force and tangent to an independent Eigen assembly.
The shell compares the complete graph to the quadratic reference (sharing the
analytic rotation primitive); it also validates EAS4 local equilibrium,
condensation and directional derivatives. Reference geometry setup is separate
from the timed element evaluations. EAS4 is an experimental formulation, not a
production FEMaster option. These targets do not build or link FEMaster core.
