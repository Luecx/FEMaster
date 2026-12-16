# Experimental static expression C3D8 benchmark

Build FEMaster in Release with double precision and the same CPU optimization flags for all paths:
```sh
cmake -S . -B build-bench -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS="-march=native"
cmake --build build-bench -j4
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 ./build-bench/bin/FEMaster --benchmark-solid 100000
```
Running without arguments runs this benchmark with 100000 evaluations per path per round. An input deck argument still selects the regular solver.

Four paths: split expression evaluation, fused expression evaluation, current C3D8 kinematic helpers with the geometric assembly loop, and an independently written fixed-size Eigen implementation with shared gradients. All produce E, B, unweighted geometric stiffness, and detJ; no material law, quadrature weighting or global assembly. All inputs vary over 64 deterministic cases, full dense outputs are materialized and compared componentwise before timing. Each path gets 1024 warmup calls, seven timed rounds, rotated execution order, and a median/min/max summary. The existing path includes FEMaster's original determinant checks; the other two implementations assume the valid geometry verified by the reference. All input binding and output conversion is included; constructing the case set and numerical validation are not timed. No performance claim until measured on the target machine.

## Ablation paths
Run all eleven paths by default, or select a single path:
```sh
taskset -c 0 ./build-bench/bin/FEMaster --benchmark-solid 1000000 expression_ssa
```
The seven new paths are expression_unrolled, expression_inline, expression_ssa,
expression_factored, expression_staged, expression_hybrid, expression_pullback.
The first three isolate output expansion, local forced-inline evaluation and
unique temporary slots. The factored path uses F = I + u^T grad. The staged path
separates geometry and strain; hybrid evaluates geometry with a typed Eigen DAG.
Pullback uses the affine F(u) chain rule and symbolic local strain derivatives.
Stage boundaries are explicit, not automatically selected by a general compiler.
Single-path runs still validate against FEMaster on all 64 cases before timing.

## Second ablation round
Five additional dense-output paths: expression_direct (SSA direct output), expression_reciprocal (shared denominators), expression_factored_direct (factored + reciprocal + direct), expression_pullback_direct, expression_structured (symbolic local derivatives + block pullback). Previous eleven paths unchanged. The structured path asserts at compile time that the local Hessian has three identical diagonal blocks and zero off-diagonal blocks; it is specialized to affine solid kinematics. Reciprocal optimization assumes finite regular-domain inputs and is not strict IEEE equivalent. SIMD batching and compact-output assembly are separate future experiments; all current paths materialize the same dense results. Single-path perf stat includes startup, validation and warmup in the process-wide counters.

## Third ablation round
Adds expression_compact_view, compile-time structural traits (diagonal, symmetric, repeated diagonal blocks, scalar identity blocks), non-owning output views, and a generic packet evaluator over the scalar DAG. The structural checks use exact symbolic root equality. Views are valid only while the owning kernel's output remains valid and unchanged.

Use --benchmark-solid N batch or --benchmark-solid N assembly to isolate new groups; all runs them after the dense benchmark. Batch compares scalar Eigen, expression DAG packets, and hand-coded Eigen Array packets, with identical AoS-to-packet packing and dense output. Lane count follows Eigen compile-time ISA (8 AVX512, 4 AVX, otherwise 2); the fallback may be scalar if no SIMD is enabled. Tail lanes are evaluated but not counted. Assembly compares weighted geometric stiffness accumulation for eight IPs per element, also computes E/B, no constitutive stiffness or global sparse scatter. The direct structured path avoids the intermediate dense 24x24 geometric contribution. This is a solid specialization, not a fully general automatic tensor contraction planner.

## MITC4FRT full-element benchmark
```sh
taskset -c 0 ./build-bench/bin/FEMaster --benchmark-shell 10000
```
Pass native or expression as an optional final argument to isolate timing.
The benchmark includes generalized membrane, bending and MITC4 shear strains,
first derivatives, complete stress-weighted geometric tangent (including second
SO(3) derivatives), material tangent, internal force and objective drilling
stabilization. The material is an identical synthetic SPD linear generalized
section in both paths; no material-history or global assembly work is timed.
Reference geometry and symbolic quadratic coefficients are prepared before timing.
The native path calls the actual FRTShell methods with a benchmark workspace,
bypassing section/material-state initialization. The expression path derives
quadratic coefficients from symbolic Hessians, pushes the coefficients through
the same cached reference maps, and uses the full nonlinear chain rule for nodal
rotations. SO(3) is a shared exact analytic primitive, not symbolically expanded
into trigonometric scalar nodes. The optimized quadratic specialization is
specific to homogeneous quadratic Cartesian kinematics, not a generic compiler
pass. Sixteen cases include warped geometry, small/large rotations and a finite
rigid rotation; all output components and a directional finite difference of the
full tangent are checked before timing. Production shell evaluation is unchanged.

## Shell reference-cache ablation
The shell benchmark now runs native, cached, stateless and compact modes.
```sh
taskset -c 0 ./build-bench/bin/FEMaster --benchmark-shell 100000
taskset -c 0 ./build-bench/bin/FEMaster --benchmark-shell 100000 stateless
```
The cached path retains the original quadratic coefficient cache. Stateless
rebuilds the symbolic quadratic forms and reference transformations on each
evaluation in fixed-size per-evaluator scratch, with no additional numeric
element cache. Compact retains only eight 8x8 linear reference maps per element
and rebuilds the quadratic forms. Both new paths transform whole forms instead
of calling the MITC interpolation for each coefficient. All paths still share
the existing native reference geometry cache; this is an ablation of the
additional expression cache, not of all persistent FEMaster geometry.
Selected stateless mode allocates neither cached nor compact coefficients per
case. The existing expression alias selects cached. All selected expression
paths undergo full componentwise and directional finite difference checks.
Reported workspace size excludes temporary stack allocations.

## Generic quadratic and nonlinear block pullback experiment
New shell mode generic: zero additional persistent element cache. The mathematical
strain expression is unchanged. compile_quadratic proves homogeneous degree two
with respect to the selected variable using conservative DAG degree analysis,
generates all component Hessians in one fused plan, and verifies independence
of the state. Nonhomogeneous/nonquadratic expressions are rejected by this
specialization and can use the existing ordinary symbolic compiler.
BlockPullback is reusable for independent local vector maps, with complete
second-order chain rule. RotatedVector adapts analytic SO(3) derivatives.
The shell still explicitly selects the quadratic/cartesian specialization,
supplies MITC reference maps, and binds local vector fields. This is not yet a
fully automatic heterogeneous DAG with arbitrary nonlinear primitives.
The solid expression_generic path is a direct mathematical expression with
automatic B/G, equivalent to the prior factored-direct path; it is a
readability/control baseline rather than a new optimization.

## Unified differentiation API experiment
New shell mode automatic. The three-argument compile(inputs(parameters...),
outputs(f), wrt(state)) chooses a homogeneous-quadratic backend automatically
when certified by the DAG, otherwise falls back to the symbolic value/Jacobian/
component Hessian kernel. The coefficient extraction API is available only
for certified homogeneous quadratic expressions. The tensor-level field
compiler lowers position_field and rotate_field descriptors into a generic
local nonlinear pullback. The shell still uses an explicit staging boundary
between reference-form generation and local field mapping, and the SO(3)
provider is external. This is a staged compiler API, not yet arbitrary
nonlinear scalar DAG lowering. No persistent additional numeric element cache.
Old paths retained for ablation, production code untouched.

## Scalar-only MITC4FRT graph
New shell benchmark mode scalar. frt_scalar.h defines the position, rotated
director, compatible strains, MITC4 shear interpolation, local transformation
and drilling energy as expressions. The common graph generates the Jacobian
and stress-weighted Hessian; the drilling energy generates force and tangent.
No quadratic compiler or explicit nonlinear pullback is used on this path.
The scalar Rodrigues functions are regular at zero; their analytic first and
second scalar derivatives participate in the ordinary chain rule. The weighted
Hessian uses generic reverse-over-forward symbolic differentiation.
Reference geometry and the section law remain external inputs. No extra
persistent numeric element cache. The large-graph path initially uses a
compiled compact schedule with a runtime instruction loop, not fully unrolled
native code; prior benchmark modes remain for comparison. The compiler capacity
and constexpr budget are increased for the full graph experiment.

Scalar mode now uses the existing compile-time unrolled SSA evaluator (64-instruction template chunks, no runtime opcode dispatch). The scalar_loop mode retains the instruction loop for comparison. Both use identical symbolic expressions and inputs, with the respective existing workspace planners (SSA vs liveness reuse). No additional per-element cache. The full scalar graph and its unrolled instantiation require build validation.

The scalar benchmark now uses noinline blocks of 256 statically unrolled SSA instructions, with a shared invocation-local workspace and static calls between blocks. The scalar_loop reference and all previous benchmark variants are retained; the previous fully inlined scalar evaluation is no longer instantiated in the shell benchmark. The output gather uses a compact loop. The intent is to reduce optimizer memory and compile time; this has not yet been measured. Graph construction and constexpr resource costs are unchanged. The existing evaluate_local API is unchanged for the older paths.

Expression-level lowering memoization: each stateless expression type is lowered once per Graph. Exact type identity is represented by the address of a distinct inline constexpr object, not a hash of a compiler type name. A temporary cache maps this identity to its scalar root IDs. All recursive calls and compiler output roots use this cache. The existing scalar hash-consing remains unchanged. No cache entries survive into the runtime program. The shell benchmark prints lowered expression counts and cache hits. The constexpr budget is deliberately not increased. Cache lookup is currently a reverse linear search; capacity limits are explicit. Build-time performance remains to be verified.

All-IP experiment: frt_expression_all_ip (mode all_ip) uses one strain DAG and one drilling DAG over all four quadrature points. Geometric Hessian and drilling energy are integrated symbolically. The generic IncrementalSession retains SSA values per worker, groups nodes by exact variable dependency masks and output reachability, and invalidates only affected groups on changed input binding. Groups are topologically ordered and evaluated as statically unrolled noinline chunks of 256 instructions. Bind/evaluate/get must be performed exclusively through the session while it owns a kernel. No persistent per-element cache. The existing per-IP paths remain for comparison. Numerical and compile-time validation pending.

Graph optimizer ablation: --benchmark-shell 10000 graphs builds the strain and drilling DAGs using all combinations of no rewrites, local common-factor extraction, bounded three-term associative normalization, and both; it compares forward-forward, forward gradient followed by reverse sweeps, and reverse gradient followed by forward sweeps. Graph construction diagnostics run as normal C++ code; raw/live/arithmetic/dead counts and generation time are reported, not kernel timings. Capacity failures are reported rather than silently increasing limits. The new all_ip_opt benchmark compiles the combined rewrite candidate with the same reverse-then-forward differentiation as all_ip and accepts it only if the total reachable node count decreases; otherwise it falls back to the baseline graph. This is a node-count heuristic, not a proof of runtime improvement. Both paths use the same incremental unrolled evaluator and numerical checks. Rewrites assume finite regular-domain arithmetic, not strict IEEE evaluation order. No element-specific derivative rules. Full build/validation pending.

The standalone expression_graphs diagnostic now includes sparse symbolic edge pushing (reverse vertex elimination with symmetric sparse Hessian edges) for each rewrite mode. It prunes vertices independent of the differentiation variables, merges repeated operands, and compares Hessians against existing symbolic differentiation on three deterministic finite input vectors including zero rotation. Capacity failures are reported. This pass uses runtime sparse maps during graph construction only; no unrolled kernel is instantiated and no production FE code is changed.

Structured benchmark mode: all quadrature and MITC tying point coefficient Hessians are generated from homogeneous quadratic tensor expressions with a shared scalar DAG. SymmetricQuadraticKernel emits upper-triangular coefficients only; the generic mapped compiler supplies symmetric pullback and squared-energy assembly. No per-element numerical cache, no external AOT generator. The existing scalar and automatic paths remain as controls. The new path uses the existing analytic SO(3) primitive and native reference geometry; incremental coefficient reuse is not yet enabled. Build and numerical validation pending.

Profiling: run FEMaster --benchmark-shell 100000 structured_profile. This first runs the unchanged uninstrumented Structured throughput benchmark for seven complete rounds, then a separate instrumented pass with nine phase totals, wall time, and measured clock-pair overhead (not subtracted). Drilling field mapping and squared-energy assembly are measured together; the strain field map includes initialization. Benchmark round selection now rotates the active methods only and rejects incomplete timing arrays. No production changes.

Mixed tensor expressions (experimental): block_row/block_matrix and concatenate<axis> keep rectangular blocks as typed expression children; swap_axes preserves trailing derivative dimensions. tensor_derivative, tensor_jacobian and tensor_hessian apply recursive shape-preserving rules to arithmetic, matrix products, dot products, inverse, stack, concat, transpose and reshape. Unsupported primitives fall back to local scalar AD. The existing scalar lowering is still used at execution compilation; this is a first tensor-level differentiation path, not a new dense tensor runtime backend. The standalone expression_graphs target includes a small block matrix Jacobian/Hessian comparison against existing scalar AD. Structured shell benchmark unchanged.

Mixed tensor backend: compile_tensor(inputs(...),outputs(...)) now evaluates block assembly, stack, slicing, reshape, transpose, axis swaps, dot/outer/cross products, symmetric upper-triangle mirroring, diagonal, SO(3), and recursive tensor derivatives directly using typed nodes. Rank >2 uses fixed-size row-major Tensor; rank 0–2 retains the existing scalar/Eigen API. Type-identical nodes are shared, and binding invalidates only dependent nodes (bitwise unchanged inputs reuse all results). Dense numerical storage remains per worker; no per-element cache. Unknown derivative primitives still have scalar-backend fallback only; direct tensor compilation requires supported primitive rules. Existing compile() scalar backend and Structured shell benchmark remain unchanged. Standalone expression_graphs includes direct/scalar consistency, changed input and zero-work reuse tests. No external AOT. Symmetric is a construction from the upper triangle, not a claim about arbitrary matrices. Build and performance validation pending.
