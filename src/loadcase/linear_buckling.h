/**
 * @file linear_buckling.h
 * @brief Linear buckling analysis using affine null-space constraints.
 *
 * @details
 * Solves the classical linear (eigenvalue) buckling problem:
 *
 *      K φ = λ (−K_g) φ,
 *
 * with constraints enforced via the affine null-space map u = u_p + T q.
 * Steps (high level):
 *   1) Pre-buckling static solve in reduced space (A q = b) to get displacements.
 *   2) From the pre-buckling field, compute stresses at integration points.
 *   3) Assemble geometric stiffness K_g (active DOFs).
 *   4) Reduce both K and K_g with T: A = Tᵀ K T, B = Tᵀ K_g T.
 *   5) Solve reduced generalized EVP: A φ = λ (−B) φ for the requested modes.
 *   6) Expand mode shapes back to node×6 layout for writing.
 *
 * Notes
 * -----
 * - This null-space route keeps the reduced A symmetric positive definite
 *   (assuming feasible constraints and SPD K), which is nice for solvers.
 * - Inhomogeneous constraints are handled via u_p in the preload solve;
 *   buckling itself is homogeneous (eigen problem).
 *
 * @author  Finn
 * @date    15.09.2025
 */

#pragma once

#include "loadcase.h"
#include "../constraints/transformer/constraint_transformer.h"
#include "../solve/sparse/solve_sparse.h"

namespace fem { namespace loadcase {

/**
 * @brief Executes linear eigenvalue buckling about the current model preload.
 *
 * execute() solves the constrained static preload from current ModelData conditions
 * and collector-derived activations, recovers stresses and assembles geometric stiffness.
 * The homogeneous reduced eigenproblem K phi = lambda (-K_g) phi then returns
 * the requested buckling factors and modes. This object retains eigenvalue,
 * solver and diagnostic settings; condition history and reusable named groups
 * remain model-owned throughout both phases.
 */
struct LinearBuckling : public LoadCase {
    // User inputs
    Index num_eigenvalues = 10;               ///< Number of buckling modes requested.
    Precision sigma = 0;                      ///< Target shift for eigenvalue search (0 = smallest).

    // === Debug / diagnostics ===
    /// If non-empty, write elastic stiffness (K, A) here.
    /// Will be suffixed "_K.mtx", "_A.mtx".
    std::string stiffness_file;

    /// If non-empty, write geometric stiffness (Kg, B) here.
    /// Will be suffixed "_Kg.mtx", "_B.mtx".
    std::string geom_file;

    using Method = constraint::ConstraintTransformer::Method;
    Method constraint_method = Method::Elimination;

    // Solver selection
    solver::SolverDevice device = solver::CPU;
    solver::SolverMethod method = solver::DIRECT;


    // Analysis identity
    std::string type_name() const override { return "LINEARBUCKLING"; }

protected:
    // Lifecycle hooks
    void validate() const override;
    void prepare ()       override;
    void execute ()       override;
};
}} // namespace fem::loadcase
