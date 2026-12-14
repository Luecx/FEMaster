# Spectra shift-invert selection experiment

Standalone executable; no FEMaster library, model, input deck or GoogleTest.

From the repository root:

```sh
cmake -S experiments/spectra_shift_selection -B build/spectra_shift -DCMAKE_BUILD_TYPE=Release
cmake --build build/spectra_shift -j
ctest --test-dir build/spectra_shift -V
```

The same Eigen 5.0.1 and Spectra v1.2.0 versions as FEMaster are fetched.
Existing source trees can be reused with
`-DFETCHCONTENT_SOURCE_DIR_EIGEN=/path/to/eigen` and
`-DFETCHCONTENT_SOURCE_DIR_SPECTRA=/path/to/spectra`.

## What is checked?

Two symmetric generalized problems A x = lambda B x, with B SPD and
known eigenvalues 1 through 60: one diagonal and one coupled.
The reference spectrum is also checked with Eigen's dense solver.
Compare Spectra's built-in sparse LU with an independent SimplicialLDLT
operator matching FEMaster's portable CPU factorization.

Each run requests five eigenvalues, compares all three selection rules,
uses both a small and a full Lanczos subspace, and checks convergence,
physical eigenvalues and relative eigenpair residuals.

For sigma = 30.25, expected physical eigenvalues (sorted ascending):

| Selection | Expected |
| --- | --- |
| LargestMagn | 28, 29, 30, 31, 32 |
| LargestAlge | 31, 32, 33, 34, 35 |
| SmallestAlge | 26, 27, 28, 29, 30 |

For sigma = 59.25, LargestAlge is expected to return 1, 2, 3, 4, 60:
only one eigenvalue is above the shift, and the remaining transformed
eigenvalues are negative. The largest negative transformed eigenvalues
are the ones furthest below the shift. A shift above the spectrum tests
the case where there are no positive transformed eigenvalues.

A near-eigenvalue shift (30.999) tests sensitivity to large transformed
eigenvalues; exact eigenvalue shifts are deliberately excluded because
the shifted matrix would be singular.

The program prints actual vs expected values, the number above the shift,
iteration count, maximum residual and PASS/FAIL for all 120 combinations.
Any mismatch, nonconvergence or factorization failure returns a nonzero
exit code. This is a validation experiment, not an assertion that every
case will converge for a particular backend or subspace size.
