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
The compiler analyzes structural constants and nonzero coefficients; only
distinct demanded runtime values occupy slots owned by the kernel. Structural
copies such as reshape, slice and joins forward logical coefficient indices at
compile time instead of allocating duplicate storage. The public get() still
materializes an independent dense tensor. Alternatively, get_into<I>(array)
writes the entire dense result directly into an existing std::array of the
correct size. No runtime tensor views, external
workspaces, runtime allocations or threads are required.

## Source layout

The active unified library uses one class or record per header and focused
operation headers. The top-level headers remain forwarding includes for the
existing benchmarks. The superseded first-generation type-tree backend has
been removed from this directory (the separate older expression experiments
remain unchanged).

- `core/`: tensor, shape and shape metafunction.
- `graph/model/`: graph, node, expression, limits, and operation types.
- `graph/ops/`: individual tensor operations, differentiation API, map and
  quadrature integration.
- `graph/sparse/`: component analysis, recipes, demand and CSE.
- `graph/codegen/`: scalar graph, lowering, scheduling and emitters.
- `compiler/`: static kernel and compile entry point.
- `condensation/`: graph derivatives of local unknowns, pivoted numerical
  solve, Schur reduction and the quadratic local-equilibrium driver.
- `elements/solid/`, `elements/shell/`: formulations. Shell code is
  subdivided into reference geometry, kinematics, MITC, drilling and potential.
- `test.cpp`, `condensation/test.cpp`: standalone analytical tests.

All differentiation appends axes. Bilinear operations share the product rule;
stack and concatenation are single variadic nodes. Inverse and determinant are
single 3x3 primitives with analytic rules. The determinant derivative uses the
cofactor tensor (also a bilinear contraction); it does not require invertibility.
Rotation coefficients support derivatives through order two. Current compile-time
construction limits: 2048 nodes, 8192 edges, 64 input and output slots, rank 12.
Scalar Hessians use upper-triangle symmetry for the supported smooth
operations. Constant polynomial/rational expressions are folded; transcendental
functions are evaluated at runtime. Identical sum-of-product patterns across all tensor nodes
share a numerical slot after exact structural comparison. Pure linear scaling
chains are fused without duplicating products. This can change the
floating-point addition order, and assumes finite values. All scalar recipes are statically expanded using flat compile-time indices.
No contraction or output tables are interpreted at runtime; dense output
coefficients are written through static indices, including structural zeros.
Input copying and numerical primitives such as transcendental functions
use their own code. General cross-node arithmetic fusion and lifetime-based slot reuse are
not implemented.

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
The unified benchmark uses a local kernel in each call. Its numerical
slots do not survive the call, allowing the C++ optimizer to eliminate
intermediate stores. The reported storage size is the logical kernel size,
not the actual machine-code stack usage.


## Full-element tangent benchmark

The standalone target compares the complete 24x24 C3D8 tangent with eight
Gauss points, not just strain and geometric stiffness. The input is reference
geometry, displacement, and a fully dense 6x6 material matrix C (row-major).
For a constant material tangent the benchmark evaluates S = C E with
Green-Lagrange engineering strains. All 36 coefficients of C are independent;
half the validation cases are non-symmetric. The geometric contribution is
computed from the strain Hessian at fixed PK2 stress, not by differentiating
the stress-dependent term again. The result uses FEMaster column-major storage.

```sh
cmake -S . -B build-bench
cmake --build build-bench --target expression_solid_full -j8
taskset -c 0 ./build-bench/bin/expression_solid_full 100000
```

The `femaster_reproduced` reference transcribes the C3D8 shape derivatives,
reference and current Jacobian mappings, B matrix, and stiffness assembly from
c3d8.cpp, element_solid.ipp and element_solid_compute.ipp. It includes the
repeated Jacobian evaluations of the production path. The fused Eigen reference
shares intermediates instead. The unified path compiles the IP contributions
once and adds the eight contributions directly into the element output.
An optional target uses the actual FEMaster C3D8 kinematic routines with the
same prescribed material law and assembly, requiring a build of femaster_core:

```sh
cmake --build build-bench --target expression_solid_full_native -j8
taskset -c 0 ./build-bench/bin/expression_solid_full_native 100000
```

Pass 0 to either executable for validation only. Both check every coefficient
at each IP and for the integrated element, and compare the directional tangent
against a finite-difference derivative of the independently assembled force.
No temperature, material-state history, virtual material dispatch, global
scatter or element-level object traversal is included. This is a numerical
tangent benchmark, not a full solver operation.


## Experimental flat scalar source backend

```sh
cmake -S . -B build-bench
cmake --build build-bench --target expression_solid_full_ssa -j8
taskset -c 0 ./build-bench/bin/expression_solid_full_ssa 100000
```

This adds `expression_ssa` to the same full-element tangent comparison.
The build-time generator takes the same optimized tensor plan, lowers each
multiplication, addition, negation, division and supported scalar primitive
to an individual scalar node, applies primitive common-subexpression
elimination and prunes dead nodes. It writes one ordinary C++ local variable
per live node and explicit output additions to
`build-bench/solid_full_generated.cpp`. The numerical routine contains no
expression templates, runtime graph, index tables or intermediate storage
array. The eight integration points are still accumulated in a loop.

The source backend supports the C3D8 arithmetic, inverse, determinant and basic
transcendental primitives; Rodrigues primitives are not implemented yet.
It is an optional benchmark, not a change to the existing compile() API.


The same target also emits `build-bench/solid_full_scheduled.cpp` and
benchmarks `expression_ssa_scheduled`. For fully populated primal matrix
products it interleaves four adjacent scalar result recipes, issuing ready
operations of the same kind together. It preserves all primitive nodes,
arithmetic dependencies and each dot product's summation order. Sparse
derivative contractions remain unchanged. This is a scheduling experiment
for automatic SLP vectorization, with no explicit SIMD or new numerical
algorithm. Both source variants are checked independently.

The target additionally compares `expression_ssa_hybrid` (generated source:
`build-bench/solid_full_hybrid.cpp`). The hybrid source backend retains a
primal matrix product only when it has at least 256 scalar multiplications,
at least four columns, and **every** coefficient recipe matches a full dense
dot product without fixed coefficients, merged terms or partial demand.
Everything else uses the existing sparse scalar SSA lowering. In C3D8 the
two selected products are C*B (6x6 times 6x24) and B^T*(C*B) (24x6 times 6x24).
The emitted fixed-size row-major matrix kernels operate on aligned local
arrays, vectorizing across contiguous columns within one integration point.
No IP batching, material symmetry assumption, runtime graph or external
workspace is introduced. This is a conservative experimental threshold, not
an architecture-specific cost model; matrix dot product summation order may
differ from scalar SSA. The benchmark reports scalar and matrix arithmetic
separately and independently validates this path.

The additional `expression_ssa_hybrid_fused` benchmark emits
`build-bench/solid_full_hybrid_fused.cpp`. It recognizes a single terminal
dense product, optionally plus a coefficient-wise expression and multiplied
by one common scalar, with either normal or transposed output. It fuses only
if the dense product is not needed by those other expressions. The generic
output microkernel computes one row at a time, applies the epilogue and writes
directly to the destination (or accumulates, as in the element benchmark).
For a transposed output the operands are transposed and swapped first, so
the kernel writes consecutive destination coefficients without transposing a
full product. The optional addition is currently a dense aligned local
array, even when some entries are structural zeros; this deliberately trades
extra additions for regular SIMD memory access. No full terminal product
buffer or per-coefficient scalar output store is emitted. Other output
patterns fall back to the existing hybrid path; the C3D8 benchmark asserts
that its expected terminal fusion was found.

## Contracted pullbacks and runtime nonlinear material

`pullback(f,u,seed)` returns the vector-Jacobian product with the shape of u.
It propagates tensor adjoints only along paths depending on u, instead of
constructing the Jacobian of f. `contracted_hessian(f,u,seed)` requires an
independent seed and differentiates that contracted gradient. It is the
Hessian of the scalar contraction with fixed seed. Missing reverse rules
explicitly fail (not all operations or derivative-contraction nodes are
supported yet); existing forward differentiation stays unchanged.

`hex8_potential.h` demonstrates the split with two generated kernels:

* Kinematics computes strain E, gradient G, deformation gradient F, B and
  quadrature factor once.
* A runtime material callback evaluates energy density, stress and tangent.
  The example callback itself is generated from a separate scalar material
  potential using the same pullback and contracted Hessian rules.
* Assembly computes the force from the pullback of strain with respect to F,
  and the geometric stiffness from the contracted strain Hessian with respect
  to u at fixed stress. This does not construct the full 6 x 24 x 24 strain
  Hessian. The dense material products still use the hybrid kernel backend.

The benchmark uses two runtime-selectable quartic hyperelastic potentials
with a fully dense symmetric quadratic material term, and compares energy,
force and tangent against an independent Eigen assembly with hand-derived
material response. It also checks
directional derivatives from energy to force and force to tangent.
The baseline forms the dense material tangent product and a full
24 x 24 output; a separate symmetric variant is described below.
The sparse planner already proves that the geometric stiffness has 192
nonzero entries but only 36 distinct coefficient slots, exactly the
symmetric 8 x 8 pattern, without an element-specific block operation.

```sh
cmake -S . -B build-bench
cmake --build build-bench --target expression_solid_potential -j8
taskset -c 0 ./build-bench/bin/expression_solid_potential 100000
```
Pass 0 for validation only. Generated code is
`build-bench/solid_potential_generated.cpp`. No changes to the earlier solid
comparison target or production material interface are required.


### Symmetric potential assembly

The same benchmark now compares `expression_potential_symmetric` with
`expression_potential` and Eigen. The symmetric definition explicitly wraps
the material product in `symmetric()`; its input tangent must be symmetric
(as guaranteed for the Hessian of a twice continuously differentiable
material potential). The hybrid lowerer recognizes the resulting upper
triangle demand for any square matrix product, verifies every demanded
recipe, and emits a row-wise triangular kernel with a contiguous column
loop for SIMD. Other demand patterns retain the previous fallback. This
does not infer symmetry of arbitrary dense material matrices.

For C3D8 the product C*B remains dense (1,584 arithmetic operations);
B^T*(C*B) computes 300 rather than 576 coefficients (3,300 instead of
6,336 arithmetic operations). The output emitter additionally checks
that mirrored output coefficients share the same SSA value, and updates
only one triangle for each integration point. The wrapper mirrors the
completed matrix once, after all eight points. The full dense baseline
and independent Eigen validation remain available. No change to the
production element or material API.

## MITC4FRT shell potential benchmark

```sh
cmake -S . -B build-bench
cmake --build build-bench --target expression_shell_potential -j8
taskset -c 0 ./build-bench/bin/expression_shell_potential 100000
```

Standalone FP64 benchmark of the finite-rotation four-node shell with four
integration points, four tying points, warped reference geometry, and the
same dense symmetric linear section and drilling potential as the previous
FRT benchmark. It uses separately generated tensor kernels for local SO(3)
rotation (including first and second derivatives), compatible strains,
contracted geometric Hessians, drilling, section response and triangular
material assembly. The runtime part reuses the nodal rotations over all points,
applies the MITC/deskew and local reference mappings and their transposes,
and pulls Cartesian Hessians back through independent nodal rotation fields.
The geometric Hessian is represented by 8x8 coefficients instead of a
full strain-component Hessian. Drilling uses 12x12 Cartesian coefficients.

The comparison is an independent Eigen quadratic-form implementation of the
same strain and drilling expressions, sharing reference geometry and the
local SO(3) map with the generated path. It is not a call to the production
FEMaster element. Both paths compute the full energy, four strains and B
matrices, force and tangent. Directional finite differences independently
verify the two potential derivatives, including finite rotations.
Reference point data (including strain offsets) are initialized outside
the timed loop, as with the native shell. No element-level geometric
Hessian cache is stored. The existing native and structured shell
benchmarks remain unchanged. Pass 0 for validation only.

## Complete MITC4FRT potential

```sh
cmake -S . -B build-bench
time cmake --build build-bench --target expression_shell_complete -j8
taskset -c 0 ./build-bench/bin/expression_shell_complete 100000
```

The complete graph in `frt_shell_complete.h` describes all four integration
points and four MITC tying points, including nodal rotations, the reference
geometry, deskew, local strain transforms, drilling and the dense symmetric
linear elastic section potential. Reference shape functions, nodal directors
and geometry are generated separately since they do not depend on q.
The benchmark verifies this setup against the independent Eigen reference;
setup is excluded from all timed paths. The current-configuration graph
reuses the nodal rotations and tying quantities and derives B, force and
the full tangent directly from the strains and integrated scalar potential:

```cpp
auto f = pullback(W,q,g.constant(1.));
auto K = symmetric(jacobian(f,q));
```

The reference matrices follow the exact block/diagonal structure generated
by reference_point; the section C is symmetric positive definite, including
C(2,2)>0. No explicit second-order rotation/MITC chain rule or Eigen
assembly is used by this path. The earlier hand-staged expression and
Eigen quadratic-form paths remain in the same benchmark. The complete
graph is an experiment in generality rather than an optimized kernel:
the scalar source backend currently does not recover the dense material
matrix products from the differentiated potential. The large graph is
lowered by the same coefficient analysis with heap-backed storage at
build time, not evaluated as constexpr. It emits straight-line blocks
with internal lifetime-reused temporary slots to keep optimizer resource
usage bounded. No runtime graph, derivative evaluation or external
workspace is required. The generated numerical code is in
`build-bench/shell_complete_generated.cpp`. Pass 0 for validation only.

## Element-local unknowns and MITC4FRT EAS4

```sh
cmake -S . -B build-bench
time cmake --build build-bench --target expression_shell_eas -j8
taskset -c 0 ./build-bench/bin/expression_shell_eas 100000
cmake --build build-bench --target expression_condensation
./build-bench/bin/expression_condensation
```

The same shell graph optionally adds four membrane-only enhanced strain
parameters. In parent coordinates the three enhanced membrane components
are (r*alpha0, s*alpha1, r*alpha2+s*alpha3). They are mapped using the
center membrane transformation and the center/reference point surface
measure ratio, giving zero quadrature-weighted mean. MITC shear, drilling,
and the existing linear elastic section remain unchanged. This is an
experimental EAS4 formulation: the algebra, zero mean and derivatives
are validated, not a full mechanical locking or stability qualification.

```cpp
auto q = g.variable<24>();
auto alpha = g.internal<4>();
// W is the full integrated potential including the enhanced strains.
return condense(W,q,alpha);
```

The symbolic `condense` produces W, fq, Kqq, fa, Kqa, Kaa, optionally
preceded by other requested outputs. The numerical driver
`evaluate_condensed_quadratic` invokes a separately generated
`stationarity(W,alpha)` kernel at alpha=0, solves for the internal equilibrium,
then invokes the block kernel and performs the Schur reduction. A pivoted
local solve supports nonsingular indefinite systems and rejects singular
ones. No explicit matrix inverse, external workspace or solver-global
unknowns are introduced. The driver requires a potential quadratic in
alpha; nonquadratic materials will require a local Newton driver. The
reported B is the partial derivative at fixed alpha; the reported K is the
fully condensed tangent.

The benchmark compares the old three paths and the additional EAS4 path.
EAS4 deliberately has a different checksum. It validates reference geometry,
zero-mean enhanced modes, local equilibrium, an independently assembled
Eigen EAS energy/strain/force, and finite differences of the reduced energy
and force with alpha re-equilibrated after each perturbation. Reference setup
is excluded from all timed paths. The original targets are unchanged.
