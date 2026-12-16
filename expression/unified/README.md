# Unified tensor expression prototype

Include `expression.h`. The library is single-threaded, owns every tensor
value, and has one compile/evaluate path. No views, separate workspaces,
runtime allocations, or external dependencies.

## Source layout

- core/shape.h, tensor.h, node.h: basic types.
- nodes/: mathematical operations, with local evaluation and derivative rules.
- core/bilinear.h: shared product rule and derivative-axis bookkeeping for all
  bilinear operations. The mathematical contraction lives in its own node header.
- core/derivative.h: Jacobian and Hessian convenience wrappers.
- compiler/graph.h: type-level topological traversal and deduplication.
- compiler/compiler.h: owned tensor values and evaluation.
- test.cpp: analytical and structural derivative checks.

Structural operations have explicit eval and diff implementations; there is
no generic Copy/Map abstraction. Reshape copies the array, Slice copies a
contiguous interval, transpose swaps axes, and blocks copy their entries.
Differentiation appends axes, including for non-scalar variables.

The older experimental implementations remain untouched. This prototype
recomputes every non-input node per evaluation; no numerical caching or
performance claim. Rotation coefficients support derivatives through order two,
and inverse/determinant support 3x3 matrices.

Build: `cmake --build build-bench --target expression_unified -j64`
Run: `./build-bench/bin/expression_unified`
Standalone: `c++ -std=c++20 -O2 expression/unified/test.cpp -o /tmp/expression_unified`
