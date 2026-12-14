/**
 * @file solve_eigval_dense_cpu.cpp
 * @brief Dense full-spectrum eigenvalue solves for requests with k >= N.
 *
 * Spectra computes at most N-1 eigenpairs. For small reduced systems the
 * complete spectrum is computed using Eigen's self-adjoint eigensolvers.
 * The dense problem is independent of the sparse spectral transformation
 * whenever a positive definite metric is available directly.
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

namespace {

// A full spectrum requires quadratic storage and cubic work. Do not silently
// densify a large sparse FE model just because the requested count is large.
constexpr Index max_dense_size = 2048;

void check_dense_size(Index n) {
    logging::error(n > 0 && n <= max_dense_size,
        "Dense full-spectrum eigval solve requires 0 < N <= ", max_dense_size,
        "; N=", n);
}

/** @brief Orders the complete spectrum by physical eigenvalues. */
void sort_dense_pairs(std::vector<EigvalPair>& pairs, EigvalOpts::Sort sort) {
    using Sort = EigvalOpts::Sort;
    std::sort(pairs.begin(), pairs.end(),
        [sort](const EigvalPair& a, const EigvalPair& b) {
            switch (sort) {
                case Sort::LargestAlge:  return a.value > b.value;
                case Sort::LargestMagn:
                    if (std::abs(a.value) != std::abs(b.value))
                        return std::abs(a.value) > std::abs(b.value);
                    return a.value < b.value;
                case Sort::SmallestMagn:
                    if (std::abs(a.value) != std::abs(b.value))
                        return std::abs(a.value) < std::abs(b.value);
                    return a.value < b.value;
                case Sort::SmallestAlge: default: return a.value < b.value;
            }
        });
}

} // namespace

/**
 * Computes all eigenpairs of the simple symmetric problem A x = lambda x.
 *
 * Eigenvectors are Euclidean-orthonormal. A spectral shift is unnecessary
 * when computing the entire spectrum.
 *
 * @param A Symmetric sparse matrix.
 * @param opts Solver mode and output sorting rule.
 * @return All N eigenpairs.
 */
std::vector<EigvalPair>
eigval_simple_dense_cpu(const SparseMatrix& A, const EigvalOpts& opts) {
    check_dense_size(A.rows());
    logging::error(opts.mode == EigvalMode::Regular || opts.mode == EigvalMode::ShiftInvert,
        "Simple eigval problem supports only Regular or ShiftInvert");

    logging::info(true, "Eigval (simple): dense full spectrum, N=", A.rows());

    Timer t{}; t.start();

    const DynamicMatrix A_dense = DynamicMatrix(A);
    Eigen::SelfAdjointEigenSolver<DynamicMatrix> eig(A_dense);
    logging::error(eig.info() == Eigen::Success,
        "Dense simple eigval solve failed");

    std::vector<EigvalPair> out;
    out.reserve(A.rows());
    for (Index i = 0; i < A.rows(); ++i)
        out.push_back({ eig.eigenvalues()(i), eig.eigenvectors().col(i) });

    sort_dense_pairs(out, opts.sort);

    t.stop();
    logging::info(true, "Eigval (simple/dense) elapsed: ", t.elapsed(), " ms");

    return out;
}

/**
 * Computes all numerically finite eigenpairs of A x = lambda B x.
 *
 * For modal problems with positive definite B, solve (A, B) directly.
 * For buckling, solve B x = mu A x using the positive elastic metric A
 * and recover lambda = 1 / mu. B may be indefinite or singular.
 *
 * If a modal mass matrix is singular, use A as the metric when possible,
 * otherwise use S = A - sigma B, which must be positive definite. The
 * reciprocal problem B x = mu S x gives lambda = sigma + 1 / mu.
 * Numerically null reciprocal eigenpairs represent infinite eigenvalues.
 *
 * Eigenvectors are normalized in the A metric for buckling and the B metric
 * for modal problems, as in the corresponding Spectra modes.
 *
 * @param A Symmetric sparse left matrix.
 * @param B Symmetric sparse right matrix.
 * @param opts Solver mode, fallback shift and output sorting rule.
 * @return All numerically finite eigenpairs.
 */
std::vector<EigvalPair>
eigval_general_dense_cpu(const SparseMatrix& A, const SparseMatrix& B, const EigvalOpts& opts) {
    check_dense_size(A.rows());
    logging::error(opts.mode == EigvalMode::ShiftInvert
                || opts.mode == EigvalMode::Buckling
                || opts.mode == EigvalMode::Cayley,
        "Generalized eigval problem supports only ShiftInvert, Buckling, or Cayley");

    const Index n = A.rows();
    const bool buckling = opts.mode == EigvalMode::Buckling;
    logging::info(true, "Eigval (gen): dense full spectrum, N=", n);

    Timer t{}; t.start();

    const DynamicMatrix A_dense = DynamicMatrix(A);
    const DynamicMatrix B_dense = DynamicMatrix(B);

    Eigen::GeneralizedSelfAdjointEigenSolver<DynamicMatrix> eig;
    Precision sigma = 0;
    bool reciprocal = buckling;
    if (buckling) {
        logging::error(Eigen::LLT<DynamicMatrix>(A_dense).info() == Eigen::Success,
            "Dense buckling eigval solve requires positive definite A");
        eig.compute(B_dense, A_dense);
    } else if (Eigen::LLT<DynamicMatrix>(B_dense).info() == Eigen::Success) {
        eig.compute(A_dense, B_dense);
    } else {
        reciprocal = true;
        if (Eigen::LLT<DynamicMatrix>(A_dense).info() == Eigen::Success) {
            eig.compute(B_dense, A_dense);
        } else {
            sigma = static_cast<Precision>(opts.sigma);
            logging::error(std::isfinite(sigma), "Dense generalized eigval fallback requires a finite shift");
            const DynamicMatrix S_dense = A_dense - sigma * B_dense;
            logging::error(Eigen::LLT<DynamicMatrix>(S_dense).info() == Eigen::Success,
                "Dense generalized eigval solve with singular B requires positive definite A or A - sigma B");
            eig.compute(B_dense, S_dense);
        }
    }

    logging::error(eig.info() == Eigen::Success, "Dense generalized eigval solve failed");

    const DynamicVector& values = eig.eigenvalues();
    const DynamicMatrix& vectors = eig.eigenvectors();
    const DynamicMatrix& norm_matrix = buckling ? A_dense : B_dense;
    const Precision mu_tolerance = Precision(n) * std::numeric_limits<Precision>::epsilon()
                                 * values.cwiseAbs().maxCoeff();

    std::vector<EigvalPair> out;
    out.reserve(n);
    for (Index i = 0; i < n; ++i) {
        DynamicVector x = vectors.col(i);
        Precision lambda = values(i);
        if (reciprocal) {
            // A small reciprocal eigenvalue alone does not imply infinity:
            // a genuinely small but nonzero Bx can yield a large finite mode.
            if (std::abs(lambda) <= mu_tolerance) {
                const DynamicVector bx = B_dense * x;
                const DynamicVector bound = B_dense.cwiseAbs() * x.cwiseAbs();
                if (bx.stableNorm() <= Precision(n) * std::numeric_limits<Precision>::epsilon()
                                     * bound.stableNorm())
                    continue;

                // Recover a small reciprocal eigenvalue from its Rayleigh quotient.
                const Precision bx_energy = x.dot(bx);
                const Precision metric_energy = x.dot(A_dense * x) - sigma * bx_energy;
                lambda = bx_energy / metric_energy;
            }
            logging::error(lambda != Precision(0),
                "Dense generalized eigval reciprocal eigenvalue could not be resolved");
            lambda = sigma + Precision(1) / lambda;
        }
        logging::error(std::isfinite(lambda),
            "Dense generalized eigval returned a nonfinite eigenvalue");

        const Precision norm = x.dot(norm_matrix * x);
        logging::error(std::isfinite(norm) && norm > Precision(0),
            "Dense generalized eigval requires a positive eigenvector metric norm");
        x /= std::sqrt(norm);
        out.push_back({ lambda, x });
    }

    sort_dense_pairs(out, opts.sort);

    t.stop();
    logging::info(true, "Eigval (gen/dense) elapsed: ", t.elapsed(), " ms");

    return out;
}

} // namespace fem::solver::detail
