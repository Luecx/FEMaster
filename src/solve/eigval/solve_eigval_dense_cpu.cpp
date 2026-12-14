/**
 * @file solve_eigval_dense_cpu.cpp
 * @brief Dense full-spectrum eigenvalue solves for requests with k >= N.
 *
 * Spectra computes at most N-1 eigenpairs. When the caller requests the
 * complete spectrum, the sparse matrices are converted to dense storage and
 * solved directly with Eigen's self-adjoint eigensolvers. This only happens
 * for very small reduced systems, so the dense cost is irrelevant.
 *
 * Returned eigenvalues and eigenvector normalizations match the corresponding
 * Spectra modes, so callers do not need to distinguish the two paths.
 *
 * @see EigvalOpts
 * @author Finn Eggers
 * @date 14.12.2026
 */

#include "solve_eigval_cpu.h"

#include <Eigen/Cholesky>
#include <Eigen/Eigenvalues>

#include <algorithm>
#include <cmath>
#include <limits>

namespace fem::solver::detail {

/**
 * Computes all eigenpairs of the simple symmetric problem A x = lambda x.
 *
 * The dense matrix is decomposed by Eigen's SelfAdjointEigenSolver. The
 * eigenvectors are orthonormal, matching both Spectra simple modes.
 *
 * @param A Symmetric sparse matrix.
 * @param opts Solver options; only used for logging.
 * @return All N eigenpairs in ascending eigenvalue order.
 */
std::vector<EigvalPair>
eigval_simple_dense_cpu(const SparseMatrix& A, const EigvalOpts& opts) {
    (void) opts;

    logging::info(true, "Eigval (simple): dense full spectrum, N=", A.rows());

    Timer t{}; t.start();

    // Decompose the dense symmetric matrix
    const DynamicMatrix A_dense = DynamicMatrix(A);

    Eigen::SelfAdjointEigenSolver<DynamicMatrix> eig(A_dense);
    logging::error(eig.info() == Eigen::Success,
        "Dense simple eigval solve failed");

    // Collect all pairs; Eigen already sorts ascending
    std::vector<EigvalPair> out;
    out.reserve(A.rows());
    for (Index i = 0; i < A.rows(); ++i) {
        out.push_back({ eig.eigenvalues()(i), eig.eigenvectors().col(i) });
    }

    t.stop();
    logging::info(true, "Eigval (simple/dense) elapsed: ", t.elapsed(), " ms");

    return out;
}

/**
 * Computes all finite eigenpairs of the generalized problem A x = lambda B x.
 *
 * The same shift sigma as in the sparse transforms is used. With the shifted
 * matrix S = A - sigma B the problem is rewritten as
 *
 *     B x = mu S x,     lambda = sigma + 1 / mu,
 *
 * which Eigen solves through the Cholesky factor of S. S must therefore be
 * positive definite; this holds for the negative modal shift and for buckling
 * shifts below the lowest positive load factor.
 *
 * Eigenpairs with mu = 0 belong to lambda = infinity (for example massless or
 * unloaded directions) and are dropped. A pair is treated as infinite when
 * |mu| <= N eps max|mu|.
 *
 * Vectors are normalized like Spectra: x^T A x = 1 in Buckling mode and
 * x^T B x = 1 in ShiftInvert and Cayley mode.
 *
 * @param A Symmetric sparse left matrix.
 * @param B Symmetric sparse right matrix.
 * @param opts Solver options providing mode and shift.
 * @return All finite eigenpairs in ascending eigenvalue order.
 */
std::vector<EigvalPair>
eigval_general_dense_cpu(const SparseMatrix& A, const SparseMatrix& B, const EigvalOpts& opts) {
    logging::error(opts.mode == EigvalMode::ShiftInvert
                || opts.mode == EigvalMode::Buckling
                || opts.mode == EigvalMode::Cayley,
        "Generalized eigval problem supports only ShiftInvert, Buckling, or Cayley");

    const Index     n     = A.rows();
    const Precision sigma = static_cast<Precision>(opts.sigma);

    logging::info(true, "Eigval (gen): dense full spectrum, sigma=", sigma, ", N=", n);

    Timer t{}; t.start();

    // Dense operands and shifted matrix S = A - sigma B
    const DynamicMatrix A_dense = DynamicMatrix(A);
    const DynamicMatrix B_dense = DynamicMatrix(B);
    const DynamicMatrix S_dense = A_dense - sigma * B_dense;

    // Check positive definiteness of S before Eigen uses its Cholesky factor
    Eigen::LLT<DynamicMatrix> llt(S_dense);
    logging::error(llt.info() == Eigen::Success,
        "Dense generalized eigval solve requires A - sigma B to be positive definite");

    // Solve B x = mu S x; eigenvectors are S-normalized
    Eigen::GeneralizedSelfAdjointEigenSolver<DynamicMatrix> eig(B_dense, S_dense);
    logging::error(eig.info() == Eigen::Success,
        "Dense generalized eigval solve failed");

    const DynamicVector& mu      = eig.eigenvalues();
    const DynamicMatrix& vectors = eig.eigenvectors();

    // mu = 0 corresponds to an infinite eigenvalue
    const Precision mu_tolerance = Precision(n)
                                 * std::numeric_limits<Precision>::epsilon()
                                 * mu.cwiseAbs().maxCoeff();

    // Matrix whose inner product normalizes the returned vectors
    const DynamicMatrix& norm_matrix = opts.mode == EigvalMode::Buckling ? A_dense : B_dense;

    std::vector<EigvalPair> out;
    out.reserve(n);
    for (Index i = 0; i < n; ++i) {
        if (std::abs(mu(i)) <= mu_tolerance) continue;

        // Back-transform the eigenvalue: lambda = sigma + 1 / mu
        const Precision lambda = sigma + Precision(1) / mu(i);

        // Rescale the vector to the Spectra normalization of this mode
        DynamicVector   x    = vectors.col(i);
        const Precision norm = x.dot(norm_matrix * x);
        if (norm > Precision(0)) x /= std::sqrt(norm);

        out.push_back({ lambda, x });
    }

    std::sort(out.begin(), out.end(),
        [](const EigvalPair& a, const EigvalPair& b) { return a.value < b.value; });

    t.stop();
    logging::info(true, "Eigval (gen/dense) elapsed: ", t.elapsed(), " ms");

    return out;
}

} // namespace fem::solver::detail
