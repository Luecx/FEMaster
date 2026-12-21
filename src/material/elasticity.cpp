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

#include "../continuum/kinematics/cauchy_green_right.h"
#include "../continuum/strain/strain_green_lagrange.h"
#include "../continuum/stress/stress_pk2.h"

#include <Eigen/Cholesky>
#include <Eigen/LU>

#include <cmath>
#include <stdexcept>

namespace fem::material {

/** @brief Returns the default number of material history variables. */
Index Elasticity::state_size() const {
    // Stateless materials do not require any history variables.
    return 0;
}

/** @brief Initializes the default stateless material history. */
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
 * @return Converged Green-Lagrange strain including the solved E_zz.
 */
GreenLagrangeStrain Elasticity::evaluate_plane_stress(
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

    return evaluate_reduced(strain, old_state, new_state, stress, tangent, A);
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
 * @return Converged Green-Lagrange strain including all solved components.
 */
GreenLagrangeStrain Elasticity::evaluate_uniaxial_stress(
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

    return evaluate_reduced(strain, old_state, new_state, stress, tangent, A);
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
 * The initial metric is repaired if necessary. Full Newton steps are tried
 * first and halved only if the metric or material response is invalid, or the
 * free-stress residual fails to decrease. Every evaluation starts from the
 * same committed material history.
 * Symmetrization is performed only after condensation of the exact tangent.
 *
 * @param strain Prescribed Green-Lagrange strain; free entries are start values.
 * @param old_state Committed material-point history row.
 * @param new_state Optional output row for the updated history.
 * @param stress PK2 stress with exactly zero free components.
 * @param tangent Optional condensed and symmetrized material tangent.
 * @param A Plane-stress (1x6) or uniaxial-stress (5x6) coordinate selection matrix.
 * @return Converged Green-Lagrange strain; prescribed components are unchanged.
 */
template<int N>
GreenLagrangeStrain Elasticity::evaluate_reduced(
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
    if (!strain.is_valid()) {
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

        logging::error(GreenLagrangeStrain(E).is_valid(),
            "Elasticity: no admissible initial metric for stress reduction");
    }

    constexpr Index max_iterations = 50;
    constexpr Index max_halvings = 20;
    constexpr Precision tolerance = Precision(1e-10);

    // Evaluate the starting state. Every trial below uses the same old_state;
    // a successful evaluation overwrites the separate output history row.
    Mat6 D;
    evaluate_impl(GreenLagrangeStrain(E), old_state, new_state, stress, &D);

    // Solve A S(E) = 0 by Newton iteration directly on the full strain vector.
    // The correction lies in the range of A^T, so prescribed strains stay fixed.
    for (Index i = 0; ; ++i) {
        const Vector r = A * stress.voigt();
        const Matrix J = A * D * A.transpose();
        const Precision norm = r.norm();
        const Precision scale = J.diagonal().cwiseAbs().maxCoeff();

        logging::error(std::isfinite(norm) && J.allFinite() && scale > Precision(0),
            "Elasticity: invalid stress reduction residual or tangent");

        // Scale the stress residual by the local stiffness to remove units.
        if (norm <= tolerance * scale) {
            break;
        }

        // Check convergence again after the last permitted correction.
        logging::error(i < max_iterations,
            "Elasticity: stress reduction did not converge within ", max_iterations, " iterations");

        const Vec6 dE = -A.transpose() * J.partialPivLu().solve(r);
        logging::error(dE.allFinite(), "Elasticity: invalid stress reduction correction");

        // Try the full Newton step first. Halve it only if the trial is invalid
        // or fails to reduce the free stresses. Reuse the accepted tangent and
        // stress at the next iteration instead of evaluating them again.
        bool accepted = false;
        Precision alpha = 1;

        for (Index k = 0; k < max_halvings; ++k, alpha *= Precision(0.5)) {
            const Vec6 trial = E + alpha * dE;
            const GreenLagrangeStrain trial_strain(trial);

            if (!trial_strain.is_valid()) {
                continue;
            }

            try {
                evaluate_impl(trial_strain, old_state, new_state, stress, &D);
            } catch (const std::runtime_error&) {
                // A failed constitutive return map is also an invalid trial.
                continue;
            }

            const Precision trial_norm = (A * stress.voigt()).norm();
            if (D.allFinite() && std::isfinite(trial_norm) &&
                (trial_norm < norm || trial_norm <= tolerance * scale)) {
                E = trial;
                accepted = true;
                break;
            }
        }

        logging::error(accepted, "Elasticity: stress reduction line search failed");
    }

    // Project onto the prescribed components to enforce exact zeros.
    const Mat6 P = Mat6::Identity() - A.transpose() * A;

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

    // Return the converged strain with the solved free components
    return GreenLagrangeStrain(E);
}

// Explicitly instantiate the two supported stress reductions in this file.
template GreenLagrangeStrain Elasticity::evaluate_reduced<1>(
    const GreenLagrangeStrain&, const Precision*, Precision*, PK2Stress&, Mat6*,
    const StaticMatrix<1, 6>&
) const;

template GreenLagrangeStrain Elasticity::evaluate_reduced<5>(
    const GreenLagrangeStrain&, const Precision*, Precision*, PK2Stress&, Mat6*,
    const StaticMatrix<5, 6>&
) const;

} // namespace fem::material
