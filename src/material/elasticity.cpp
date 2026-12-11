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
    static const StaticMatrix<5, 6> A = (StaticMatrix<5, 6>() <<
        0, 1, 0, 0, 0, 0,
        0, 0, 1, 0, 0, 0,
        0, 0, 0, 1, 0, 0,
        0, 0, 0, 0, 1, 0,
        0, 0, 0, 0, 0, 1
    ).finished();

    evaluate_reduced(strain, old_state, new_state, stress, tangent, A);
}

namespace {

/** @brief Repairs the free strains of an inadmissible initial metric. */
template<int N>
Vec6 initialize_reduced_strain(const GreenLagrangeStrain& strain) {
    Vec6 E = strain.voigt();

    if (strain.is_admissible()) {
        return E;
    }

    if constexpr (N == 1) {
        // C33 must exceed the Schur-complement lower bound.
        const Mat3 C = strain.right_cauchy_green().tensor();
        const Mat2 B = C.topLeftCorner<2, 2>();
        const Vec2 b = C.topRightCorner<2, 1>();
        const Eigen::LLT<Mat2> llt(B);

        logging::error(llt.info() == Eigen::Success,
            "Elasticity: non-positive-definite in-plane metric");

        E(static_cast<Index>(Stress::Component::ZZ)) =
            Precision(0.5) * b.dot(llt.solve(b));
    } else {
        // Only E11 is prescribed; reset all remaining strains.
        E.tail<5>().setZero();
    }

    logging::error(GreenLagrangeStrain(E).is_admissible(),
        "Elasticity: no admissible initial metric for stress reduction");

    return E;
}

} // namespace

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
    static_assert(N == 1 || N == 5);
    using Vector = StaticVector<N>;
    using Matrix = StaticMatrix<N, N>;

    const Mat6 P = Mat6::Identity() - A.transpose() * A;
    const Vec6 E = initialize_reduced_strain<N>(strain);
    const Vec6 Ep = P * E;

    Vector q = A * E;
    Mat6 D;

    const auto strain_at = [&](const Vector& q) {
        return GreenLagrangeStrain(Vec6(Ep + A.transpose() * q));
    };

    const auto evaluate = [&](const Vector& q, Vector& r, Matrix* J) {
        PK2Stress S;

        evaluate_impl(
            strain_at(q), old_state, J ? new_state : nullptr,
            S, J ? &D : nullptr
        );

        r = A * S.voigt();

        if (J) {
            stress = S;
            *J = A * D * A.transpose();
        }
    };

    math::NewtonSolver<Vector, Matrix> solver;
    solver.maximum_iterations = 51;
    solver.residual_tolerance = Precision(1e-10);
    solver.maximum_line_search_iterations = 20;
    solver.early_failure_detection = false;

    const bool converged = solver.solve(
        q, evaluate,
        [&](const Vector& q) { return strain_at(q).is_admissible(); }
    );

    logging::error(converged,
        "Elasticity: stress reduction failed: ", solver.failure_reason());

    stress = PK2Stress(Vec6(P * stress.voigt()));

    if (tangent) {
        *tangent = D - D * A.transpose()
            * (A * D * A.transpose()).partialPivLu().solve(A * D);

        *tangent = (Precision(0.5) * P
            * (*tangent + tangent->transpose()) * P).eval();
    }
}

template void Elasticity::evaluate_reduced<1>(
    const GreenLagrangeStrain&, const Precision*, Precision*, PK2Stress&, Mat6*,
    const StaticMatrix<1, 6>&
) const;

template void Elasticity::evaluate_reduced<5>(
    const GreenLagrangeStrain&, const Precision*, Precision*, PK2Stress&, Mat6*,
    const StaticMatrix<5, 6>&
) const;

} // namespace fem::material
