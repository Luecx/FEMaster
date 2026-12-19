/**
 * @file solve_eigval.h
 * @brief Sparse symmetric partial eigval solvers (CPU, optional MKL/PARDISO).
 *
 * @details This header declares a compact API (backed by Spectra) to compute a
 *          small number (k) of extremal eigenpairs of large, **symmetric** and
 *          sparse problems:
 *
 *              • Simple:       A x = λ x
 *              • Generalized:  A x = λ B x
 *
 *          Supported modes:
 *              • Regular      – classic matrix–vector products (no solves)
 *              • ShiftInvert  – (A - σB)^{-1}B x   [simple: (A - σI)^{-1} x]
 *              • Buckling     – (A - σB)^{-1}A x   (returns physical λ)
 *              • Cayley       – (A - σB)^{-1}B x   (alternate transform)
 *
 *          Notes:
 *              • All paths assume symmetry; no unsymmetric/LU fallbacks.
 *              • With -DUSE_MKL, linear solves use MKL PardisoLDLT; otherwise
 *                Eigen's SimplicialLDLT is used.
 *              • GPU is not implemented here; requests fall back to CPU.
 *
 * @author
 *   Created by Finn Eggers (c) <finn.eggers@rwth-aachen.de>
 *   All rights reserved.
 * @date   Created on 19.09.2025
 */

#pragma once

#include "../../core/core.h"     // Precision, DynamicVector/Matrix, SparseMatrix
#include "../solve_device.h"           // SolverDevice

#include <vector>
#include <utility>
#include <optional>

namespace fem::solver {

/**
 * @struct EigvalPair
 * @brief A single eigval/vector pair (lambda, x).
 */
struct EigvalPair {
    Precision     value;
    DynamicVector vector;
};

/**
 * @enum EigvalMode
 * @brief Selects the transformation/operator to be used by the solver.
 */
enum class EigvalMode {
    Regular,      ///< No shift: standard operator (A or pair (A,B) with Cholesky)
    ShiftInvert,  ///< Simple: (A - σI)^{-1};  Generalized: (A - σB)^{-1}B
    Buckling,     ///< Generalized: (A - σB)^{-1}A   (physical λ)
    Cayley        ///< Generalized: (A - σB)^{-1}B   (alternate transform)
};

/**
 * @struct EigvalOpts
 * @brief Execution parameters for the eigval solvers.
 */
struct EigvalOpts {
    EigvalMode mode = EigvalMode::Regular; ///< Transform / operator
    double    sigma = 0.0;               ///< Shift (used by ShiftInvert/Buckling/Cayley)
    Index     maxit = 3000;              ///< Max Arnoldi/Lanczos iterations
    double    tol   = 1e-8;              ///< Relative residual tolerance

    /// Spectral selection rule (on transformed values for sparse shift-invert).
    enum class Sort { LargestAlge, LargestMagn, SmallestAlge, SmallestMagn } sort = Sort::SmallestAlge;
};

/**
 * @brief Simple symmetric problem:  A x = λ x
 * @param device  CPU/GPU (GPU currently falls back to CPU)
 * @param A       Symmetric sparse matrix
 * @param k       Number of eigenpairs to compute (k > 0); k >= n requests the full spectrum (dense, n <= 2048)
 * @param opts    Algorithm options (mode must be Regular or ShiftInvert)
 * @return        Up to min(k, n) eigenpairs; dense results are sorted by physical `opts.sort`
 */
std::vector<EigvalPair>
eigvals(SolverDevice device,
        const SparseMatrix& A,
        Index k,
        const EigvalOpts& opts = {});

/**
 * @brief Generalized symmetric problem:  A x = λ B x
 * @param device  CPU/GPU (GPU currently falls back to CPU)
 * @param A       Symmetric sparse stiffness/left matrix
 * @param B       Symmetric sparse mass/right matrix
 * @param k       Number of eigenpairs to compute (k > 0); k >= n requests all finite pairs (dense, n <= 2048)
 * @param opts    Algorithm options (mode must be ShiftInvert, Buckling, or Cayley)
 * @return        Up to min(k, n) eigenpairs; dense results are sorted by physical `opts.sort`
 */
std::vector<EigvalPair>
eigvals(SolverDevice device,
        const SparseMatrix& A,
        const SparseMatrix& B,
        Index k,
        const EigvalOpts& opts);

/**
 * @brief Optional physical eigenvalue bounds and limit for modal extraction.
 *
 * A zero max_count requests all modes and requires an upper bound.
 * Inclusive bounds are expanded by a small roundoff tolerance; native
 * open intervals are contracted by the same tolerance. A missing lower
 * bound retains the usual lowest-frequency (negative-shift) convention.
 */
struct EigvalRange {
    std::optional<Precision> lower;
    std::optional<Precision> upper;
    Index max_count = 0;
    bool inclusive = false;
};

/**
 * Extracts the lowest max_count modes within the requested bounds, or all
 * modes when max_count is zero. A bounded, truncated interval emits a warning.
 * The result is sorted by ascending physical eigenvalue.
 */
std::vector<EigvalPair>
eigvals(SolverDevice device, const SparseMatrix& A, const SparseMatrix& B,
        const EigvalRange& range, const EigvalOpts& opts,
        bool* interval_unresolved = nullptr);

/**
 * Extracts generalized eigenpairs inside an open eigenvalue interval.
 *
 * Sparse eigensolvers can compute at most N-1 eigenpairs; small systems
 * can fall back to a dense full-spectrum solve. If a non-null
 * interval_unresolved pointer is supplied and the solver cannot establish
 * complete interval coverage without the Nth eigenpair, the function returns
 * an empty vector and sets the flag to true. Callers can then use a direct
 * physical response solver. Otherwise, incomplete coverage remains an error.
 *
 * @param interval_unresolved Optional flag for the sparse coverage limit.
 * @return Complete interval eigenpairs unless the flag reports unresolved.
 */
std::vector<EigvalPair>
eigvals(SolverDevice device,
        const SparseMatrix& A,
        const SparseMatrix& B,
        Precision min_val,
        Precision max_val,
        const EigvalOpts& opts,
        bool* interval_unresolved = nullptr);

} // namespace fem::solver
