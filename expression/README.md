# Tensor expressions

Element formulations are tensor graphs, differentiated symbolically and
translated into ordinary C++ by a build-time source generator. The generator
executes graph construction and sparsity analysis as ordinary C++, not in
constant evaluation. The numerical kernel is then compiled by the C++ compiler.
No graph interpreter or template expansion of the numerical operations is
required for element execution.

## Layout

- `core/`: tensor shapes and values.
- `operations/`: one class per graph operation together with its typed
  frontend (see below), plus frontends composed of several nodes.
- `differentiation/`: derivatives, pullbacks and contracted Hessians.
- `graph/`: graph representation, execution plan, sparsity analysis and source generation.
- `compiler/`: small constexpr evaluator retained for regression tests.
- `condensation/`: local equilibrium and Schur complements.
- `elements/solid/`: nonlinear C3D8 kinematics, material potential and assembly.
- `elements/shell/`: complete MITC4FRT including reference geometry, rotations,
  tying, drilling, integration and optional experimental membrane EAS4.
- `benchmark/`: stand-alone Eigen references, source generators and timings.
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
To generate a numerical function, include `graph/codegen/compile_source.h`
and call `detail::compile_source(definition, out, "kernel")`, with an output
stream. CMake does this automatically for both element benchmarks. The
generated functions accept flat row-major input and output arrays.

The separate `compile(definition)` evaluator remains only for existing
small regression tests. Its constexpr limits do not apply to the source
generators.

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
- `evaluate(in, out)`: numerical evaluation of nonlinear primitives in the regression evaluator.

Dispatch uses `std::visit`; the generator invokes the same mathematical
rules at ordinary runtime, retaining the object-oriented operations. Shared behaviour sits in small CRTP bases: `Bilinear`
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

The generated files are at `build-bench/expression/solid_generated.cpp`
and `build-bench/expression/shell_generated.cpp`. CMake regenerates them
when their generator executable changes.

The solid compares energy, force and tangent to an independent Eigen assembly.
The shell compares the complete graph to the quadratic reference (sharing the
analytic rotation primitive); it also validates EAS4 local equilibrium,
condensation and directional derivatives. Reference geometry setup is separate
from the timed element evaluations. EAS4 is an experimental formulation, not a
production FEMaster option. These targets do not build or link FEMaster core.
