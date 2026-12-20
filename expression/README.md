# Tensor expressions

Element formulations are tensor graphs, differentiated symbolically and lowered
to ordinary C++ ahead of time. Tensor copies and structural zeroes are resolved
before emission. Small dense contractions remain matrix products; large scalar
graphs are emitted in bounded blocks. No run-time graph interpreter is needed
for the generated kernels.

## Layout

- `core/`: tensor shapes and values.
- `operations/`: public tensor operations.
- `differentiation/`: derivatives, pullbacks and contracted Hessians.
- `graph/`: graph representation, sparsity analysis and source generation.
- `graph/ops/`: one class per graph operation (see below).
- `compiler/`: in-process compiled evaluation for small graphs and tests.
- `condensation/`: local equilibrium and Schur complements.
- `elements/solid/`: nonlinear C3D8 kinematics, material potential and assembly.
- `elements/shell/`: complete MITC4FRT including reference geometry, rotations,
  tying, drilling, integration and optional experimental membrane EAS4.
- `benchmark/`: stand-alone numerical references and source generators.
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
The source compiler automatically chooses scalar blocks or retained contractions.
For small regression cases, `compile(definition)` also supports binding tensor
values and evaluating directly in the process.

## Operations

Every graph node holds one operation object, an alternative of
`OperationVariant` (`graph/ops/ops.h`). The object stores only the parameters
of the node (e.g. the start of a slice or the derivative axes of a product);
operands are graph edges and the shape lives in the node. Each class bundles
everything that is specific to its operation:

- `static make(Graph&, ...)`: validate operands, fold zeros, insert the node.
- `differentiate(graph, self, variable)`: forward derivative rule.
- `pullback(adjoints, self, bar)`: reverse rule.
- `width()`: maximum number of terms per coefficient.
- `sparse(builder, self)`: coefficient structure for the sparse plan.
- `lower(lowering, self)`: scalar source lowering (default: emit recipes).
- `evaluate(in, out)`: numerical evaluation of nonlinear primitives.

Dispatch is static (`std::visit`), so graphs are still built and analysed in
constant evaluation. Shared behaviour sits in small CRTP bases: `Bilinear`
(product rule, derivative axes, coefficient terms), `Primitive` (dedicated
value slots, constant folding) and `ScalarFunction` (chain rule). Missing
derivative or reverse rules fall back to the defaults of `Operation`, which
report an error.

A new operation is one header with the class, one `.inl` with its
definitions, and one entry each in `ops.h` (including `OperationVariant`) and
`ops.inl`. The public frontends in `operations/` only call `make`.

## Build and benchmark

From the repository root with an existing Release configuration:

```sh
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
