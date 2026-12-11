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

#include "../continuum/kinematics/right_cauchy_green.h"
#include "../continuum/strain/volume_strain_green_lagrange.h"
#include "../continuum/stress/volume_stress_pk2.h"

#include <Eigen/Cholesky>
#include <Eigen/LU>

namespace fem::material {

Index Elasticity::state_size() const {
    return 0;
}

void Elasticity::initialize_state(Precision* state) const {
    (void) state;
}

void Elasticity::evaluate(const VolumeStrainGreenLagrange& strain,
                          const Precision*                 old_state,
                          Precision*                       new_state,
                          VolumeStressPK2&                 stress,
                          Mat6*                            tangent) const {
    (void) strain;
    (void) old_state;
    (void) new_state;
    (void) stress;
    (void) tangent;

    logging::error(false,
        "Elasticity model does not support three-dimensional evaluation");
}

/**
 * @brief Evaluates the plane-stress response S33 = 0 of a shell material point.
 *
 * The thickness-normal strain E_zz is the only free component. It is solved
 * from S33 = 0 on the three-dimensional response, so every model with a
 * three-dimensional `evaluate()` supports shells without further code.
 *
 * @param strain Prescribed strain; E_zz is the start value of the reduction.
 * @param old_state Committed material-point history.
 * @param new_state Optional output row for the updated history.
 * @param stress PK2 stress with S33 = 0.
 * @param tangent Optional condensed tangent with zz row and column zero.
 */
void Elasticity::evaluate_plane_stress(const VolumeStrainGreenLagrange& strain,
                                       const Precision*                 old_state,
                                       Precision*                       new_state,
                                       VolumeStressPK2&                 stress,
                                       Mat6*                            tangent) const {
    // Only the thickness-normal strain is free under plane stress
    static const std::vector<Index> free_components = {
        static_cast<Index>(VolumeStress::Component::ZZ)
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
 * @param strain Prescribed strain; all components except E_xx are start values.
 * @param old_state Committed material-point history.
 * @param new_state Optional output row for the updated history.
 * @param stress PK2 stress with S_xx as the only non-zero component.
 * @param tangent Optional condensed tangent with only the xx entry non-zero.
 */
void Elasticity::evaluate_uniaxial_stress(const VolumeStrainGreenLagrange& strain,
                                          const Precision*                 old_state,
                                          Precision*                       new_state,
                                          VolumeStressPK2&                 stress,
                                          Mat6*                            tangent) const {
    // Every component except the axial normal strain is free
    static const std::vector<Index> free_components = {
        static_cast<Index>(VolumeStress::Component::YY),
        static_cast<Index>(VolumeStress::Component::ZZ),
        static_cast<Index>(VolumeStress::Component::YZ),
        static_cast<Index>(VolumeStress::Component::XZ),
        static_cast<Index>(VolumeStress::Component::XY)
    };

    evaluate_condensed(strain, old_state, new_state, stress, tangent, free_components);
}

/**
 * @brief Condenses free strain components out of the three-dimensional response.
 *
 * Let f be the free and p the prescribed Voigt components. Newton iteration on
 * the free strains solves
 *
 *     S_f(E_p, E_f) = 0,    dE_f = -D_ff^-1 S_f,
 *
 * evaluating the full response with tangent at every trial state. Convergence
 * is measured against the stiffness scale max|diag(D_ff)|, so the criterion
 * corresponds to a strain error independent of the material's units. For
 * linear models the first update is exact and the second evaluation confirms it.
 *
 * Every Newton step is safeguarded by halving: a trial state is only evaluated
 * while its metric C = I + 2E stays positive definite, and only accepted once
 * the free stresses decrease or are converged. This keeps finite-strain models
 * inside their admissible domain without model-specific reductions.
 *
 * Each evaluation writes the history row, so after convergence it holds the
 * history of the converged state. The condensed tangent is
 *
 *     D_c = D - D_:f D_ff^-1 D_f:
 *
 * whose free rows and columns vanish analytically and are set to zero exactly.
 *
 * @param strain Prescribed strain; free components are the start values.
 * @param old_state Committed material-point history.
 * @param new_state Optional output row for the updated history.
 * @param stress Converged PK2 stress with exactly zero free components.
 * @param tangent Optional condensed tangent.
 * @param free_components Voigt indices of the stress-free components.
 */
void Elasticity::evaluate_condensed(const VolumeStrainGreenLagrange& strain,
                                    const Precision*                 old_state,
                                    Precision*                       new_state,
                                    VolumeStressPK2&                 stress,
                                    Mat6*                            tangent,
                                    const std::vector<Index>&        free_components) const {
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
        evaluate(VolumeStrainGreenLagrange(trial_voigt), old_state, new_state, stress, &full_tangent);

        const Vec6 stress_voigt = stress.voigt();

        for (Index i = 0; i < free_count; ++i) {
            free_stress(i) = stress_voigt(free_components[i]);

            for (Index j = 0; j < free_count; ++j) {
                free_tangent(i, j) = full_tangent(free_components[i], free_components[j]);
            }
        }

        return free_stress.norm();
    };

    // The free components of the supplied strain are the start values
    Vec6      strain_voigt  = strain.voigt();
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

            // C = I + 2E must stay positive definite for any finite-strain model
            const Mat3 trial_metric = VolumeStrainGreenLagrange(trial_voigt).right_cauchy_green().tensor();

            if (Eigen::LLT<Mat3>(trial_metric).info() != Eigen::Success) {
                continue;
            }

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

    // Remove the converged round-off residual so free stresses vanish exactly
    for (Index i = 0; i < free_count; ++i) {
        stress.set(static_cast<VolumeStress::Component>(free_components[i]), Precision(0));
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

    // Static condensation of the free components
    *tangent = full_tangent - free_columns * free_tangent.partialPivLu().solve(free_rows);

    // Free rows and columns vanish analytically; enforce exact zeros
    for (Index i = 0; i < free_count; ++i) {
        tangent->row(free_components[i]).setZero();
        tangent->col(free_components[i]).setZero();
    }
}

} // namespace fem::material
