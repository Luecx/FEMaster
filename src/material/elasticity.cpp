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

namespace fem::material {

Index Elasticity::state_size() const {
    return 0;
}

void Elasticity::initialize_state(Precision* state) const {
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
    evaluate_impl(strain, old_state, new_state, stress, tangent);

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
    static const SemiStaticMatrix<6> A = (StaticMatrix<1, 6>() <<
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
    static const SemiStaticMatrix<6> A = (StaticMatrix<5, 6>() <<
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
void Elasticity::evaluate_reduced(
    const GreenLagrangeStrain& strain,
    const Precision* old_state,
    Precision* new_state,
    PK2Stress& stress,
    Mat6* tangent,
    const SemiStaticMatrix<6>& A
) const {
    constexpr Index max_iterations = 50;
    constexpr Index max_halvings = 20;
    constexpr Precision tolerance = Precision(1e-10);

    Vec6 E = strain.voigt();
    Mat6 D;
    const Mat6 P = Mat6::Identity() - A.transpose() * A;

    // ---------------------------------------------------------------------
    // Numerical helpers
    // ---------------------------------------------------------------------

    const auto admissible = [](const Vec6& values) {
        const Mat3 C = GreenLagrangeStrain(values).right_cauchy_green().tensor();
        return Eigen::LLT<Mat3>(C).info() == Eigen::Success;
    };

    const auto initialize = [&]() {
        if (admissible(E)) {
            return;
        }

        if (A.rows() == 1) {
            // Plane stress: repair C33 using the in-plane Schur complement.
            const Mat3 C = GreenLagrangeStrain(E).right_cauchy_green().tensor();
            const Mat2 B = C.topLeftCorner<2, 2>();
            const Vec2 b = C.topRightCorner<2, 1>();
            const Eigen::LLT<Mat2> llt(B);

            logging::error(llt.info() == Eigen::Success,
                "Elasticity: non-positive-definite in-plane metric");

            E(static_cast<Index>(Stress::Component::ZZ)) =
                Precision(0.5) * b.dot(llt.solve(b));
        } else {
            // Uniaxial stress: reset the five free strains to zero.
            E = P * E;
        }

        logging::error(admissible(E),
            "Elasticity: no admissible initial metric for stress reduction");
    };

    const auto evaluate = [&](const Vec6& values) -> DynamicVector {
        evaluate_impl(
            GreenLagrangeStrain(values),
            old_state, new_state, stress, &D
        );

        return A * stress.voigt();
    };

    const auto converged = [&](const DynamicVector& r) {
        const DynamicMatrix Dff = A * D * A.transpose();
        const Precision scale = Dff.diagonal().cwiseAbs().maxCoeff();
        return r.norm() <= tolerance * scale;
    };

    const auto line_search = [&](const Vec6& dE, DynamicVector& r) {
        Precision alpha = 1;

        for (Index i = 0; i < max_halvings; ++i, alpha *= Precision(0.5)) {
            const Vec6 trial = E + alpha * dE;

            if (!admissible(trial)) {
                continue;
            }

            const DynamicVector r_trial = evaluate(trial);

            if (r_trial.norm() < r.norm() || converged(r_trial)) {
                E = trial;
                r = r_trial;
                return;
            }
        }

        logging::error(false,
            "Elasticity: stress reduction found no admissible descent step");
    };

    // ---------------------------------------------------------------------
    // Newton iteration
    // ---------------------------------------------------------------------

    initialize();
    DynamicVector r = evaluate(E);

    for (Index i = 0; i < max_iterations && !converged(r); ++i) {
        const Vec6 dE = -A.transpose()
            * (A * D * A.transpose()).partialPivLu().solve(r);

        line_search(dE, r);
    }

    logging::error(converged(r),
        "Elasticity: stress reduction did not converge within ", max_iterations, " iterations");

    // ---------------------------------------------------------------------
    // Static condensation
    // ---------------------------------------------------------------------

    stress = PK2Stress(Vec6(P * stress.voigt()));

    if (tangent != nullptr) {
        *tangent = D - D * A.transpose()
            * (A * D * A.transpose()).partialPivLu().solve(A * D);

        *tangent = (Precision(0.5) * (*tangent + tangent->transpose())).eval();
        *tangent = (P * (*tangent) * P).eval();
    }
}

} // namespace fem::material
