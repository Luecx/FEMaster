# MITC4FRT: current master numerical kernel

This benchmark compares the quantity prototype with FEMaster 2.11.25
(master commit `8d4eef654c620ae64fd7ceafc215dcdd2c53b145`). It is not a
production element replacement.

The extraction helper copies the actual current shell numerical routines
(SO(3) derivatives, natural strains and B, MITC4 interpolation and pullback,
material/geometric stiffness, internal force, drilling) from that checkout.
Only Model/Field/section plumbing is adapted to the same constant linear
section law and cached reference geometry as the other benchmark paths.
The helper is benchmark-only; the KinematicQuantity library has no parser
or generated source.

All paths evaluate strain, B, internal force and the complete 24x24 tangent
on the same 16 configurations, with four integration and four tying points.
The native adapter also copies strain and B into the benchmark result.
The prototype additionally computes energy; native does not. Reference
preparation, actual material history, global assembly and solver are not
timed. This is a numerical-kernel comparison, not end-to-end FEMaster
performance or a test of the full production FRTShell::evaluate entry point.

## Reproduce

From the prototype checkout root, with Eigen 5.0.1 in EIGEN_DIR:

```bash
git worktree add --detach ../femaster-native 8d4eef654c620ae64fd7ceafc215dcdd2c53b145
MASTER="$(realpath ../femaster-native)"
BENCH=expression/benchmark/shell
OUT="$(mktemp -d)"
python3 "$BENCH/native/generate.py" "$MASTER" "$OUT/native_generated.h"
FLAGS=(-std=c++20 -O3 -march=native -DNDEBUG -DEIGEN_NO_DEBUG
       -DEIGEN_DONT_PARALLELIZE -DEIGEN_UNROLLING_LIMIT=50 -DDOUBLE_PRECISION
       -I"$EIGEN_DIR")
g++ "${FLAGS[@]}" -I"$OUT" -I"$MASTER/src" -c "$BENCH/native/native_kernel.cpp" -o "$OUT/native.o"
g++ "${FLAGS[@]}" -c "$BENCH/native/compare.cpp" -o "$OUT/compare.o"
g++ "${FLAGS[@]}" -c "$BENCH/quantity_rotation.cpp" -o "$OUT/rotation.o"
g++ "${FLAGS[@]}" -c "$MASTER/src/math/so3.cpp" -o "$OUT/so3.o"
g++ "${FLAGS[@]}" -c "$MASTER/src/math/vec_util.cpp" -o "$OUT/vec_util.o"
g++ "$OUT"/*.o -o "$OUT/native_compare"
taskset -c 2 "$OUT/native_compare" 0
taskset -c 2 "$OUT/native_compare" 20000
```

All variants link the current master SO(3) implementation. The generated
header is temporary and should not be checked in. The extractor is tied
to the indicated revision; future source changes may need adapting it.
Choose an available CPU instead of CPU 2 if necessary.

## Results

AMD EPYC 9V74, GCC 14.2.0, Eigen 5.0.1, FP64, single pinned thread,
20,000 element evaluations per round, seven rounds, rotating variant order.

| Variant | Median us/element | Time / master |
|---|---:|---:|
| master_frt_numeric | 45.752 | 1.000 |
| eigen_cached | 27.957 | 0.611 |
| quantity_tying | 26.975 | 0.590 |
| quantity_combined | 26.416 | 0.577 |

Maximum absolute differences for strain, B, force and tangent:
4.17e-16, 2.78e-16, 1.34e-15, 2.67e-15.
Maximum relative directional force-tangent error: 3.57e-10.
Timed checksums agree. Per-round timing variation on the shared host
is visible in results.txt. The explicit-tying quantity path is 1.70x
as fast as the current numerical kernel and remains the recommended
simpler design; do not infer a 1.70x speedup for complete analyses.
