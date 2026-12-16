# Unified tensor expression prototype

The only execution path is compile(inputs(...), outputs(...)). Every node
has a statically shaped owned Tensor, including rank-zero scalars.
Expression types identify DAG nodes; the compiler deduplicates them and
runs a topological fold. No threads, views, separate workspaces, numerical
cache, Eigen dependency, scalar IR, or runtime allocations.

Each operation has one derivative rule. Bilinear operations append derivative
axes and retain their tensor contraction, rather than forming one expression
graph per scalar direction. Linear copy operations retain their index map
and copy all trailing derivative axes. Repeated differentiation uses the
same rules. Jacobian and Hessian are reshapes of derivatives.

Initially every evaluate() recomputes all non-input nodes. All storage is
owned by the kernel, and the inputs must be bound before evaluation.
Structural zeros and identical types are simplified; no algebraic search.

This isolated prototype intentionally leaves the older experimental
benchmarks intact. It does not yet replace the production element or
legacy expression headers. SO(3) primitives support derivatives through
second order; inverse and determinant are 3x3 compositions; division has
scalar denominator. No performance claim until measured.

Build: cmake --build build-bench --target expression_unified -j64
Run: ./build-bench/bin/expression_unified
Or directly: c++ -std=c++20 -O2 expression/unified/test.cpp -o /tmp/expression_unified
