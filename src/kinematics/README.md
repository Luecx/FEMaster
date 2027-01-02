# Kinematic quantities — MITC4FRT prototype

This is an isolated experiment based on the historical
`benchmark/static-expression-solid` branch (20c2d3b). No production structural
element has been replaced.

`KinematicQuantity<M,N>` is an evaluated geometric map containing the value,
Jacobian and one dense Hessian per output component. There is no expression
graph, parser or generated source. The nonvirtual base contains no constitutive
information. The second-order chain rule is an internal helper; fixed linear
maps can be accumulated in place. The rotation convention matches the existing
FRT element: three total axis-angle components per node.

For the shell, rotation/director derivatives are kept as small nodal blocks.
The shell's eight compatible natural strains are homogeneous quadratic forms of
positions and directors minus their reference values. The quadratic strain
class writes final DOF derivatives directly in 3x3 blocks. It does not allocate
DOF-sized Jacobians or Hessians for every vector dot product.

The MITC4 forward interpolation, tying-point deskew and integration-point
natural-to-local map are all linear in the compatible strain. We compare:

* `eigen_quadratic`: the existing independent Eigen reference from the old
  benchmark, which assembles weighted geometric Hessians directly.
* `eigen_cached`: the same Eigen reference, with its constant quadratic forms
  prepared once per reference geometry instead of rebuilt for every evaluation.
* `quantity_tying`: materialize the four scalar tying quantities and each
  integration point's eight final dense Hessians. Add the linear tying
  contributions directly into their target rows.
* `quantity_combined`: apply the same reference-only MITC/basis matrices to
  the quadratic forms before the timed evaluation, so only final IP Hessians
  are materialized.

All four use the same production SO(3) primitive, constitutive matrix,
reference geometries, four quadrature points, four tying points and drilling
energy (including its consistent Hessian). Reference coefficient setup is
excluded from the timings for all paths; the original Eigen reference reconstructs
its small quadratic forms in its evaluation, while the cached Eigen variant
removes that difference. There
is no production material-state update, global assembly, or full solve in this
microbenchmark.

## Reproduce

From the repository root, using the normal FEMaster CMake dependencies:

```sh
cmake -S . -B build-kinematic -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS_RELEASE="-O3 -march=native -DNDEBUG"
cmake --build build-kinematic --target kinematic_shell -j4
./build-kinematic/bin/kinematic_shell 0      # correctness only
./build-kinematic/bin/kinematic_shell 100000 # seven timed rounds
```

Or compile the standalone executable directly with Eigen 5.0.1, without
configuring the solver (this is how the reported results were obtained):

```sh
g++ -std=c++20 -O3 -march=native -DNDEBUG -DEIGEN_NO_DEBUG \
    -DEIGEN_DONT_PARALLELIZE -DEIGEN_UNROLLING_LIMIT=50 -DDOUBLE_PRECISION \
    -DFEM_KINEMATIC_QUANTITIES_BENCHMARK -I"$EIGEN_DIR" \
    expression/benchmark/shell/compare.cpp \
    expression/benchmark/shell/quantity_rotation.cpp \
    src/math/so3.cpp src/math/vec_util.cpp -o kinematic_shell
taskset -c 2 ./kinematic_shell 100000
```

The benchmark tests the second-order chain rule, E/B/energy/residual/tangent
against the Eigen reference, symmetry of each strain Hessian and finite
differences of the energy, force and strain Jacobians. It rotates the execution
order between rounds, checks the timed checksums and reports medians.

The prototype is deliberately restricted to the shell kernel. Beam, truss,
solid element migrations, other MITC topologies and end-to-end solver
validation remain follow-up tasks.

## Measured results

AMD EPYC 9V74, GCC 14.2.0, Eigen 5.0.1, FP64, pinned CPU 2.
Times are medians, in microseconds per element (lower is better). The shared
host has noticeable timing variation; compare paths in the same run.

| Variant | 20,000 elements x 7 rounds |
| --- | ---: |
| eigen_quadratic | 30.076 |
| eigen_cached | 28.273 |
| quantity_tying | 26.469 |
| quantity_combined | 26.470 |

The maximum absolute strain/Jacobian/energy/residual/tangent differences were
below 1.4e-15. The maximum relative directional force tangent and strain
Hessian errors were 2.6e-10 and 1.9e-9, respectively.

An earlier 100,000-element x 7 round run with the same final quantity kernel,
but before adding the cached Eigen reference, yielded 29.945, 28.684 and
25.740 us/element for eigen_quadratic, quantity_tying and quantity_combined.
The original unoptimized dense-block kernel also passed the correctness tests
and stayed within 22% of its reference.

The explicit tying path is the simpler starting point. The combined reference
forms are included as an experiment; persistent per-element caching of dense
forms should not be assumed appropriate for large models. No further
optimization is required to meet the 1.5x target.
