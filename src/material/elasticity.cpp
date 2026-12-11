/**
 * @file elasticity.cpp
 * @brief Implements default behavior of the elastic constitutive interface.
 *
 * The base implementation defines a stateless material-point layout and
 * derives plane-stress and uniaxial-stress responses from the model's
 * three-dimensional response by static condensation.
 *
 * @see Elasticity
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#include "elasticity.h"

#include "../math/newton_solver.h"

#include "../continuum/kinematics/cauchy_green_right.h"
#include "../continuum/strain/strain_green_lagrange.h"
#include "../continuum/stress/stress_pk2.h"

#include <Eigen/Cholesky>
#include <Eigen/LU>

namespace fem::material {

Index Elasticity::state_size() const {
    // Stateless materials do not require any history variables.
    return 0;
}

void Elasticity::initialize_state(Precision* state) const {
    // Nothing to initialize unless the material provides its own history.
    (void) state;
}

/**
 * @brief Evaluates the three-dimensional response with a symmetric tangent.
 */
void Elasticity::evaluate_volume(
    const GreenLagrangeStrain& strain,
    const Precision* old_state,
    Precision* new_state,
    PK2Stress& stress,
    Mat6* tangent
) const {
    // Evaluate the full constitutive law without imposing stress constraints.
    evaluate_impl(strain, old_state, new_state, stress, tangent);

    // Return the symmetric part of the material tangent, if requested.
    if (tangent != nullptr) {
        *tangent = (Precision(0.5) * (*tangent + tangent->transpose())).eval();
    }
}

/**
 * @brief Evaluates the plane-stress response S33 = 0 of a shell material
 * point.
 *
 * The thickness-normal strain E_zz is the only free component. It is solved
 * from S33 = 0 on the three-dimensional response, so every model with a
 * three-dimensional `evaluate_impl()` supports shells without further code.
 *
 * @param strain Prescribed Green-Lagrange strain; E_zz is the start value of the reduction.
 * @param old_state Committed material-point history row.
 * @param new_state Optional output row for the updated history; null leaves the history untouched.
 * @param stress Output PK2 stress with S_33 = 0.
 * @param tangent Optional condensed tangent dS/dE with zero zz row and column.
 */
void Elasticity::evaluate_plane_stress(
    const GreenLagrangeStrain& strain,
    const Precision* old_state,
    Precision* new_state,
    PK2Stress& stress,
    Mat6* tangent
) const {
    // Select S33 in Voigt order [11, 22, 33, 23, 13, 12].
    // The corresponding thickness strain E33 is the only unknown.
    static const StaticMatrix<1, 6> A = (StaticMatrix<1, 6>() <<
        0, 0, 1, 0, 0, 0
    ).finished();

    evaluate_reduced(strain, old_state, new_state, stress, tangent, A);
}

/**
 * @brief Evaluates the uniaxial-stress response of a truss material point.
 *
 * Only E_xx is prescribed. All five remaining components are solved from the
 * condition that every stress except S_xx vanishes, which also covers
 * anisotropic models whose lateral and shear strains couple to E_xx.
 *
 * @param strain Prescribed Green-Lagrange strain; every component except E_xx is a start value.
 * @param old_state Committed material-point history row.
 * @param new_state Optional output row for the updated history; null leaves the history untouched.
 * @param stress Output PK2 stress with S_xx as the only non-zero component.
 * @param tangent Optional condensed tangent dS/dE with only the xx entry non-zero.
 */
void Elasticity::evaluate_uniaxial_stress(
    const GreenLagrangeStrain& strain,
    const Precision* old_state,
    Precision* new_state,
    PK2Stress& stress,
    Mat6* tangent
) const {
    // Select all stresses except S11. Both transverse normal strains
    // and all three engineering shear strains may vary in the local solve.
    static const StaticMatrix<5, 6> A = (StaticMatrix<5, 6>() <<
        0, 1, 0, 0, 0, 0,
        0, 0, 1, 0, 0, 0,
        0, 0, 0, 1, 0, 0,
        0, 0, 0, 0, 1, 0,
        0, 0, 0, 0, 0, 1
    ).finished();

    evaluate_reduced(strain, old_state, new_state, stress, tangent, A);
}


/**
 * @brief Enforces the reduced stress state A*S(E) = 0.
 *
 * The selection matrix A extracts the free stress components. A^T maps their
 * strain corrections back into the full Voigt vector. With D = dS/dE,
 * the local Newton correction and statically condensed tangent are
 *
 *     dE = -A^T (A D A^T)^-1 A S,
 *     D_red = D - D A^T (A D A^T)^-1 A D.
 *
 * The initial metric is repaired if necessary, and Newton steps are halved
 * until the metric is positive definite and the residual decreases or
 * converges. Each trial starts from the same committed material history.
 * Symmetrization is performed only after condensation of the exact tangent.
 *
 * @param strain Prescribed Green-Lagrange strain; free entries are start values.
 * @param old_state Committed material-point history row.
 * @param new_state Optional output row for the updated history.
 * @param stress PK2 stress with exactly zero free components.
 * @param tangent Optional condensed and symmetrized material tangent.
 * @param A Plane-stress (1x6) or uniaxial-stress (5x6) coordinate selection matrix.
 */
template<int N>
void Elasticity::evaluate_reduced(
    const GreenLagrangeStrain& strain,
    const Precision* old_state,
    Precision* new_state,
    PK2Stress& stress,
    Mat6* tangent,
    const StaticMatrix<N, 6>& A
) const {
    // N is deduced from A: one free strain for shells, five for trusses.
    static_assert(N == 1 || N == 5);
    using Vector = StaticVector<N>;
    using Matrix = StaticMatrix<N, N>;

    // Repair an inadmissible starting metric by modifying only free strains.
    Vec6 E = strain.voigt();
    if (!strain.is_admissible()) {
        if constexpr (N == 1) {
            // With C = [B b; b^T C33], positive definiteness requires
            // B > 0 and C33 > b^T B^-1 b. Choose C33 = 1 + b^T B^-1 b.
            const Mat3 C = strain.right_cauchy_green().tensor();
            const Vec2 b = C.topRightCorner<2, 1>();
            const Eigen::LLT<Mat2> llt(C.topLeftCorner<2, 2>());
            logging::error(llt.info() == Eigen::Success,
                "Elasticity: non-positive-definite in-plane metric");

            E(static_cast<Index>(Stress::Component::ZZ)) =
                Precision(0.5) * b.dot(llt.solve(b));
        } else {
            // Uniaxial stress: keep E11 and reset the five free strains.
            E.tail<5>().setZero();
        }

        logging::error(GreenLagrangeStrain(E).is_admissible(),
            "Elasticity: no admissible initial metric for stress reduction");
    }

    // Split the strain into fixed prescribed components Ep and unknown free
    // components q. A has orthonormal rows, so P = I - A^T A projects onto
    // the prescribed subspace without modifying its components.
    const Mat6 P = Mat6::Identity() - A.transpose() * A;
    const Vec6 Ep = P * E;
    Vector q = A * E;

    // Full material tangent D = dS/dE at the current Newton state.
    Mat6 D;

    // Reconstruct E(q) = Ep + A^T q; only q changes during Newton.
    const auto strain_at = [&](const Vector& q) {
        return GreenLagrangeStrain(Vec6(Ep + A.transpose() * q));
    };

    // Define the local nonlinear system r(q) = A S(E(q)) = 0.
    // The chain rule gives J = dr/dq = A D A^T.
    const auto evaluate = [&](const Vector& q, Vector& r, Matrix* J) {
        PK2Stress S;

        // Line-search trials request only stresses (J == nullptr), so they
        // must not overwrite the material history or the full tangent D.
        // Every constitutive evaluation starts from the same old_state.
        evaluate_impl(
            strain_at(q), old_state, J ? new_state : nullptr,
            S, J ? &D : nullptr
        );

        // Extract the stress components that must vanish.
        r = A * S.voigt();

        if (J) {
            // Retain the full stress and tangent at the current Newton state.
            stress = S;
            *J = A * D * A.transpose();
        }
    };

    // Use the dense Newton overload with stiffness-scaled residual convergence.
    // The iteration budget allows a convergence check after 50 corrections.
    // Global early-failure heuristics are not needed for this local solve.
    math::NewtonSolver<Vector, Matrix> solver;
    solver.maximum_iterations = 51;
    solver.residual_tolerance = Precision(1e-10);
    solver.maximum_line_search_iterations = 20;
    solver.early_failure_detection = false;

    // Solve for q while rejecting trial strains with a non-positive-definite
    // metric C = I + 2E before evaluating the material law.
    const bool converged = solver.solve(
        q, evaluate,
        [&](const Vector& q) { return strain_at(q).is_admissible(); }
    );

    // Do not return an unconverged constitutive response.
    logging::error(converged,
        "Elasticity: stress reduction failed: ", solver.failure_reason());

    // Remove the remaining numerical residual from the free stresses.
    stress = PK2Stress(Vec6(P * stress.voigt()));

    if (tangent) {
        // Differentiate the constraint A S = 0 to obtain
        // dq = -(A D A^T)^-1 A D dEp. Substituting into dS = D dE
        // yields the condensed material tangent (Schur complement).
        *tangent = D - D * A.transpose()
            * (A * D * A.transpose()).partialPivLu().solve(A * D);

        // Symmetrize only after condensation of the exact tangent and
        // project both sides to set all free rows and columns to zero.
        // eval() avoids aliasing with the existing tangent storage.
        *tangent = (Precision(0.5) * P
            * (*tangent + tangent->transpose()) * P).eval();
    }
}

// Explicitly instantiate the two supported stress reductions in this file.
template void Elasticity::evaluate_reduced<1>(
    const GreenLagrangeStrain&, const Precision*, Precision*, PK2Stress&, Mat6*,
    const StaticMatrix<1, 6>&
) const;

template void Elasticity::evaluate_reduced<5>(
    const GreenLagrangeStrain&, const Precision*, Precision*, PK2Stress&, Mat6*,
    const StaticMatrix<5, 6>&
) const;

} // namespace fem::material
