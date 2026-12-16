# Unified tensor expression prototype

One statically compiled, single-threaded tensor-expression backend. The old
scalar benchmarks elsewhere in expression/ remain available for comparison.

## Usage

```cpp
#include "expression.h"
using namespace fem::tensor_expression;

auto kernel = compile([](Graph& g) {
    auto A = g.variable<3,3>();
    auto x = g.variable<3>();
    auto y = A*x;
    auto energy = dot(y,y);
    return outputs(y, derivative(energy,x), hessian(energy,x));
});
kernel.bind<0>(Tensor<Shape<3,3>>{{1,0,0,0,1,0,0,0,1}});
kernel.bind<1>(Tensor<Shape<3>>{{1,2,3}});
kernel.evaluate();
auto H = kernel.get<2>();
```

Variables are bound in declaration order; outputs are read in output order.
The lambda has no captures. Expressions contain a graph reference and a node ID
and are typed only by tensor shape. The graph exists at compile time only;
evaluation specializes each operation on its local shapes and arguments.
Tensor values are stored in contiguous slots owned by the kernel. Reshape,
slice and joins copy data, as does get(). No runtime graph interpreter, external
workspaces, runtime allocations or threads are required.

## Source layout

- core/shape.h, tensor.h: statically dimensioned tensors.
- graph/shape.h: compile-time value representation of tensor dimensions.
- graph/graph.h: flat DAG, CSE, graph differentiation and derivative memoization.
- graph/operations.h: typed expressions and user-facing operations.
- graph/kernels.h: numerical tensor contractions and 3x3 matrix primitives.
- graph/rotation.h: Rodrigues coefficients.
- graph/compiler.h: dead-node removal, storage assignment and static evaluation.
- hex8.h: C3D8 formulation using the same operations.
- test.cpp: analytical and finite-difference tests.

All differentiation appends axes. Bilinear operations share the product rule;
stack and concatenation are single variadic nodes. Inverse and determinant are
single 3x3 primitives with analytic rules. The determinant derivative uses the
cofactor tensor (also a bilinear contraction); it does not require invertibility.
Rotation coefficients support derivatives through order two. Current compile-time
construction limits: 2048 nodes, 8192 edges, 64 input and output slots, rank 12.
The kernel retains each live node's tensor slot; storage reuse is not implemented.

## Standalone benchmark (recommended during development)

Build only the new C3D8 graph and independent Eigen reference, without
compiling the old shell graphs or the FEMaster solver:

```sh
cmake --build build-bench --target expression_solid -j64
taskset -c 0 ./build-bench/bin/expression_solid 100000
```

To add the old scalar fused graph to the same comparison:

```sh
cmake --build build-bench --target expression_solid_legacy -j64
taskset -c 0 ./build-bench/bin/expression_solid_legacy 100000
```

Both standalone targets use the same 64 distorted cases, complete dense
E/B/G/detJ validation and seven timing rounds. They share the compiled new
kernel object. Native FEMaster element and legacy compact-view timings are
available only in the full benchmark below.

## Full FEMaster benchmark and tests

```sh
cmake --build build-bench --target expression_unified -j64
./build-bench/bin/expression_unified
cmake --build build-bench -j64
taskset -c 0 ./build-bench/bin/FEMaster --benchmark-solid 100000 compare
```

The existing compare group validates dense outputs across 64 cases and times
the native, Eigen, legacy fused, legacy compact and unified implementations.
Kernel storage is allocated once outside timing.
