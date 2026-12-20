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
