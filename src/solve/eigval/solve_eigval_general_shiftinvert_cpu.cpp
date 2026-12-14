/**
 * @file solve_eigval_general_shiftinvert_cpu.cpp
 * @brief Generalized ShiftInvert: (A - σB)^{-1} B x.
 *
 * @details Uses Spectra’s `SymGEigsShiftSolver` with:
 *            - Left operator:  y = (A - σB)^{-1} * (B * x)
 *            - Implemented via `ShiftInvertOpGeneral` (LDLT factorization)
 *
 *          Subspace size is chosen automatically. Returns physical eigenvalues.
 *
 * @author
 *   Created by Finn Eggers (c) <finn.eggers@rwth-aachen.de>
 *   All rights reserved.
 * @date   Created on 19.09.2025
 */

#include "solve_eigval_cpu.h"
#include "solve_eigval_shiftinvert_op_general.h"

namespace fem::solver::detail {

std::vector<EigvalPair>
eigval_general_shiftinvert_cpu(const SparseMatrix& A, const SparseMatrix& B, Index k, const EigvalOpts& opts)
{
    ShiftInvertOpGeneral op(A, B, static_cast<Precision>(opts.sigma));
    return eigval_general_shiftinvert_cpu(op, B, k, opts);
}

/** @brief Extracts eigenpairs using a caller-owned, cached shift-invert operator. */
std::vector<EigvalPair>
eigval_general_shiftinvert_cpu(ShiftInvertOpGeneral& op, const SparseMatrix& B, Index k,
                               const EigvalOpts& opts)
{
    using OpB = Spectra::SparseSymMatProd<Precision>;

    const Index n        = op.rows();
    const Index ncv_user = choose_ncv(n, k);

    logging::info(true, "Eigval (gen): ShiftInvert, sigma=", opts.sigma, ", ncv=", ncv_user);

    std::vector<EigvalPair> out;
    out.reserve(k);

    Timer t{}; t.start();

    OpB opB(B);

    Spectra::SymGEigsShiftSolver<
        ShiftInvertOpGeneral,
        OpB,
        Spectra::GEigsMode::ShiftInvert
    > eig(op, opB, k, ncv_user, static_cast<Precision>(opts.sigma));

    eig.init();
    eig.compute(to_rule(opts.sort), opts.maxit, opts.tol);

    logging::error(eig.info() == Spectra::CompInfo::Successful,
                   "Spectra generalized (ShiftInvert) failed");

    DynamicVector evals = eig.eigenvalues();
    DynamicMatrix evecs = eig.eigenvectors();
    for (Index i = 0; i < evals.size(); ++i)
        out.push_back({ static_cast<Precision>(evals[i]), evecs.col(i) });

    t.stop();
    logging::info(true, "Eigval (gen/shift-invert) elapsed: ", t.elapsed(), " ms");

    return out;
}
} // namespace fem::solver::detail
