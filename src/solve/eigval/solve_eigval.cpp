#include "solve_eigval_cpu.h"
#include "solve_eigval_gpu.h"

#include <cmath>

namespace fem::solver {

std::vector<EigvalPair>
eigvals(SolverDevice device, const SparseMatrix& A, Index k, const EigvalOpts& opts) {
    logging::error(A.rows() == A.cols(),
        "Matrix must be square");
    logging::error(k > 0,
        "Requested k must be > 0");

    detail::ensure_compressed(A);

    // Spectra cannot return the complete spectrum; solve it densely instead
    if (k >= A.rows()) return detail::eigval_simple_dense_cpu(A, opts);

    return (device == GPU)
        ? detail::eigval_simple_gpu(A, k, opts)
        : detail::eigval_simple_cpu(A, k, opts);
}

std::vector<EigvalPair>
eigvals(SolverDevice device, const SparseMatrix& A, const SparseMatrix& B, Index k, const EigvalOpts& opts) {
    logging::error(A.rows() == A.cols(),
        "A must be square");
    logging::error(B.rows() == B.cols(),
        "B must be square");
    logging::error(A.rows() == B.rows(),
        "A and B must have the same size");
    logging::error(k > 0,
        "Requested k must be > 0");

    detail::ensure_compressed(A);
    detail::ensure_compressed(B);

    // Spectra cannot return the complete spectrum; solve it densely instead
    if (k >= A.rows()) return detail::eigval_general_dense_cpu(A, B, opts);

    return (device == GPU)
        ? detail::eigval_general_gpu(A, B, k, opts)
        : detail::eigval_general_cpu(A, B, k, opts);
}

std::vector<EigvalPair>
eigvals(SolverDevice device, const SparseMatrix& A, const SparseMatrix& B, Precision min_val, Precision max_val,
        const EigvalOpts& opts, bool* interval_unresolved) {
    logging::error(A.rows() == A.cols(),
        "A must be square");
    logging::error(B.rows() == B.cols(),
        "B must be square");
    logging::error(A.rows() == B.rows(),
        "A and B must have the same size");
    logging::error(std::isfinite(min_val) && std::isfinite(max_val) && min_val < max_val,
        "Requested eigenvalue bounds must be finite and satisfy min_val < max_val");

    detail::ensure_compressed(A);
    detail::ensure_compressed(B);

    // Report only the unsupported full-spectrum case; an empty covered
    // interval is distinct from one whose sparse coverage cannot be proved.
    if (interval_unresolved) *interval_unresolved = false;

    return (device == GPU)
        ? detail::eigval_general_gpu(A, B, min_val, max_val, opts, interval_unresolved)
        : detail::eigval_general_cpu(A, B, min_val, max_val, opts, interval_unresolved);
}

std::vector<EigvalPair>
eigvals(SolverDevice device, const SparseMatrix& A, const SparseMatrix& B,
        const EigvalRange& range, const EigvalOpts& opts, bool* interval_unresolved) {
    logging::error(A.rows() == A.cols() && B.rows() == B.cols() && A.rows() == B.rows(),
        "Generalized eigval range requires equally sized square matrices");
    detail::ensure_compressed(A);
    detail::ensure_compressed(B);
    if (interval_unresolved) *interval_unresolved = false;
    if (device == GPU)
        logging::info(true, "Eigval (range): GPU path not implemented; falling back to CPU");
    return detail::eigval_general_cpu(A, B, range, opts, interval_unresolved);
}

} // namespace fem::solver
