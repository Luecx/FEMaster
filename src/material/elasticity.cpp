/**
 * @file elasticity.cpp
 * @brief Implements default behavior of the elastic constitutive interface.
 *
 * The base implementation defines a stateless material-point layout, rejects
 * three-dimensional evaluation that a concrete model has not implemented, and
 * derives the plane-stress and uniaxial-stress responses of every model from
 * its three-dimensional response by static condensation.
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
void Elasticity::evaluate(const GreenLagrangeStrain& strain,
                          const Precision*           old_state,
                          Precision*                 new_state,
                          PK2Stress&                 stress,
                          Mat6*                      tangent) const {
    evaluate_exact(strain, old_state, new_state, stress, tangent);

    if (tangent != nullptr) {
        *tangent = (Precision(0.5) * (*tangent + tangent->transpose())).eval();
    }
}

void Elasticity::evaluate_exact(const GreenLagrangeStrain& strain,
                          const Precision*           old_state,
                          Precision*                 new_state,
                          PK2Stress&                 stress,
                          Mat6*                      tangent) const {
    (void) strain;
    (void) old_state;
    (void) new_state;
    (void) stress;
    (void) tangent;

    logging::error(false,
        "Elasticity model does not support three-dimensional evaluation");
}

/**
 * @brief Evaluates the plane-stress response S33 = 0 of a shell material
 * point.
 *
 * The thickness-normal strain E_zz is the only free component. It is solved
 * from S33 = 0 on the three-dimensional response, so every model with a
 * three-dimensional `evaluate_exact()` supports shells without further code.
 *
 * @param strain Prescribed Green-Lagrange strain; E_zz is the start value of the reduction.
 * @param old_state Committed material-point history row.
 * @param new_state Optional output row for the updated history; null leaves the history untouched.
 * @param stress Output PK2 stress with S_33 = 0.
 * @param tangent Optional condensed tangent dS/dE with zero zz row and column.
 */
void Elasticity::evaluate_plane_stress(const GreenLagrangeStrain& strain,
                                       const Precision*           old_state,
                                       Precision*                 new_state,
                                       PK2Stress&                 stress,
                                       Mat6*                      tangent) const {
    // Only the thickness-normal strain is free under plane stress
    static const std::vector<Index> free_components = {
        static_cast<Index>(Stress::Component::ZZ)
    };

    evaluate_condensed(strain, old_state, new_state, stress, tangent, free_components);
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
void Elasticity::evaluate_uniaxial_stress(const GreenLagrangeStrain& strain,
                                          const Precision*           old_state,
                                          Precision*                 new_state,
                                          PK2Stress&                 stress,
                                          Mat6*                      tangent) const {
    // Every component except the axial normal strain is free
    static const std::vector<Index> free_components = {
        static_cast<Index>(Stress::Component::YY),
        static_cast<Index>(Stress::Component::ZZ),
        static_cast<Index>(Stress::Component::YZ),
        static_cast<Index>(Stress::Component::XZ),
        static_cast<Index>(Stress::Component::XY)
    };

    evaluate_condensed(strain, old_state, new_state, stress, tangent, free_components);
}

/**
 * @brief Condenses free strain components out of the three-dimensional
 * response.
 *
 * Let f be the free and p the prescribed Voigt components. Newton iteration on
 * the free strains solves
 *
 *     S_f(E_p, E_f) = 0,    dE_f = -D_ff^-1 S_f,
 *
 * evaluating the full response with its exact tangent at every trial state. Convergence
 * is measured against the stiffness scale max|diag(D_ff)|, so the criterion
 * corresponds to a strain error independent of the material's units. For
 * linear models the first update is exact and the second evaluation confirms it.
 *
 * Every Newton step is safeguarded by halving: a trial state is only evaluated
 * while its metric C = I + 2E stays positive definite, and only accepted once
 * the free stresses decrease or are converged. This keeps finite-strain models
 * inside their admissible domain without model-specific reductions.
 *
 * An inadmissible initial metric is repaired by changing only free components.
 * The condensed derivative is symmetrized only after the Schur complement.
 *
 * Each evaluation writes the history row, so after convergence it holds the
 * history of the converged state.
 *
 * The condensed tangent follows from linearizing the constraint. Splitting the
 * stress increment into prescribed and free components,
 *
 *     dS_p = D_pp dE_p + D_pf dE_f,
 *     dS_f = D_fp dE_p + D_ff dE_f = 0    =>    dE_f = -D_ff^-1 D_fp dE_p,
 *
 * so the prescribed stresses respond with
 *
 *     dS_p = (D_pp - D_pf D_ff^-1 D_fp) dE_p.
 *
 * In 6x6 form this is D_c = D - D_:f D_ff^-1 D_f:, whose free rows and columns
 * vanish analytically and are set to zero exactly.
 *
 * @param strain Prescribed Green-Lagrange strain; the free components are the start values.
 * @param old_state Committed material-point history row.
 * @param new_state Optional output row for the updated history; null leaves the history untouched.
 * @param stress Output PK2 stress of the converged state with exactly zero free components.
 * @param tangent Optional condensed tangent dS/dE with zero rows and columns at the free components.
 * @param free_components Voigt indices of the stress-free strain components.
 */
void Elasticity::evaluate_condensed(const GreenLagrangeStrain& strain,
                                    const Precision*           old_state,
                                    Precision*                 new_state,
                                    PK2Stress&                 stress,
                                    Mat6*                      tangent,
                                    const std::vector<Index>&  free_components) const {
    // ---------------------------------------------------------------------
    // Iteration controls and work arrays of the free components
    // ---------------------------------------------------------------------

    // The tolerance acts on |S_f| / max|diag(D_ff)|, i.e. on a strain error
    constexpr Index     max_iterations = 50;
    constexpr Index     max_halvings   = 20;
    constexpr Precision tolerance      = Precision(1e-10);

    const Index free_count = static_cast<Index>(free_components.size());

    Mat6          full_tangent;
    DynamicVector free_stress (free_count);
    DynamicMatrix free_tangent(free_count, free_count);

    // Evaluates the full response at a trial strain and gathers the free
    // stresses and the free tangent block. Returns the free-stress norm.
    const auto evaluate_trial = [&](const Vec6& trial_voigt) {
        evaluate_exact(GreenLagrangeStrain(trial_voigt), old_state, new_state, stress, &full_tangent);

        const Vec6 stress_voigt = stress.voigt();

        for (Index i = 0; i < free_count; ++i) {
            free_stress(i) = stress_voigt(free_components[i]);

            for (Index j = 0; j < free_count; ++j) {
                free_tangent(i, j) = full_tangent(free_components[i], free_components[j]);
            }
        }

        return free_stress.norm();
    };

    // ---------------------------------------------------------------------
    // Newton iteration S_f(E_p, E_f) = 0 on the free strain components
    // ---------------------------------------------------------------------

    // The free components of the supplied strain are the start values
    Vec6 strain_voigt = strain.voigt();

    // Repair an inadmissible start by changing only the free components.
    // The line search below then keeps all subsequent metrics positive definite.
    const Mat3 initial_metric = strain.right_cauchy_green().tensor();

    if (Eigen::LLT<Mat3>(initial_metric).info() != Eigen::Success) {
        if (free_count == 1 && free_components[0] == static_cast<Index>(Stress::Component::ZZ)) {
            // Plane stress: C33 must exceed the Schur-complement lower bound.
            const Mat2 in_plane = initial_metric.topLeftCorner<2, 2>();
            const Vec2 shear    = initial_metric.topRightCorner<2, 1>();

            const Eigen::LLT<Mat2> llt(in_plane);
            logging::error(llt.info() == Eigen::Success,
                "Elasticity: non-positive-definite in-plane metric");

            // Start one unit above the bound: C33 = lower + 1, E33 = lower / 2.
            const Precision lower = shear.dot(llt.solve(shear));
            strain_voigt(free_components[0]) = Precision(0.5) * lower;
        } else if (free_count == 5) {
            // Uniaxial stress: a diagonal metric with unit lateral entries
            // is admissible whenever the prescribed axial metric is positive.
            for (Index component : free_components) {
                strain_voigt(component) = Precision(0);
            }
        }

        const Mat3 metric = GreenLagrangeStrain(strain_voigt).right_cauchy_green().tensor();
        logging::error(Eigen::LLT<Mat3>(metric).info() == Eigen::Success,
            "Elasticity: no admissible initial metric for stress reduction");
    }

    Precision residual_norm = evaluate_trial(strain_voigt);
    bool      converged     = false;

    for (Index iteration = 0; iteration < max_iterations; ++iteration) {
        // Converged once the free stresses vanish relative to the stiffness scale
        const Precision converged_norm = tolerance * free_tangent.diagonal().cwiseAbs().maxCoeff();

        if (residual_norm <= converged_norm) {
            converged = true;
            break;
        }

        // Full Newton correction of the free strain components
        const DynamicVector correction = free_tangent.partialPivLu().solve(free_stress);

        // Halve the step until the trial metric is admissible and the free stresses decrease
        Precision step     = Precision(1);
        bool      accepted = false;

        for (Index halving = 0; halving < max_halvings; ++halving, step *= Precision(0.5)) {
            Vec6 trial_voigt = strain_voigt;

            for (Index i = 0; i < free_count; ++i) {
                trial_voigt(free_components[i]) -= step * correction(i);
            }

            // C = I + 2E must stay positive definite for any finite-strain model.
            // An inadmissible trial is not evaluated; the step is halved again.
            const Mat3 trial_metric = GreenLagrangeStrain(trial_voigt).right_cauchy_green().tensor();

            if (Eigen::LLT<Mat3>(trial_metric).info() != Eigen::Success) {
                continue;
            }

            // Accept the trial once the free stresses decrease (descent of
            // |S_f|) or are already converged; otherwise halve the step
            const Precision trial_norm = evaluate_trial(trial_voigt);

            if (trial_norm < residual_norm || trial_norm <= converged_norm) {
                strain_voigt  = trial_voigt;
                residual_norm = trial_norm;
                accepted      = true;
                break;
            }
        }

        logging::error(accepted,
            "Elasticity: stress reduction found no admissible descent step");
    }

    logging::error(converged,
        "Elasticity: stress reduction did not converge within ", max_iterations, " iterations");

    // ---------------------------------------------------------------------
    // Converged stress and statically condensed tangent
    // ---------------------------------------------------------------------

    // Remove the converged round-off residual so free stresses vanish exactly
    for (Index i = 0; i < free_count; ++i) {
        stress.set(static_cast<Stress::Component>(free_components[i]), Precision(0));
    }

    if (tangent == nullptr) {
        return;
    }

    // Rows D_f: and columns D_:f of the full tangent at the free components
    SemiStaticMatrix<6>             free_rows   (free_count, 6);
    StaticMatrix<6, Eigen::Dynamic> free_columns(6, free_count);

    for (Index i = 0; i < free_count; ++i) {
        free_rows.row(i)    = full_tangent.row(free_components[i]);
        free_columns.col(i) = full_tangent.col(free_components[i]);
    }

    // Static condensation D_c = D - D_:f D_ff^-1 D_f:, from dS_f = 0 eliminating dE_f
    *tangent = full_tangent - free_columns * free_tangent.partialPivLu().solve(free_rows);

    // Symmetrize only after eliminating the free components from the exact derivative.
    *tangent = (Precision(0.5) * (*tangent + tangent->transpose())).eval();

    // Free rows and columns vanish analytically; enforce exact zeros
    for (Index i = 0; i < free_count; ++i) {
        tangent->row(free_components[i]).setZero();
        tangent->col(free_components[i]).setZero();
    }
}

} // namespace fem::material
