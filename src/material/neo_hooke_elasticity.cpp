/**
 * @file neo_hooke_elasticity.cpp
 * @brief Implements compressible isotropic Neo-Hookean elasticity.
 *
 * The implementation evaluates the three-dimensional PK2 response from the
 * right Cauchy-Green tensor and differentiates it analytically with respect to
 * Green-Lagrange strain. Shells and trusses reuse this response through the
 * generic plane-stress and uniaxial-stress reductions of `Elasticity`.
 *
 * Tangent output is optional through the common `Elasticity` interface. A full
 * three-dimensional stress-only query therefore skips tangent construction.
 *
 * All constitutive calls are state-neutral because the Neo-Hookean law contains
 * no history variables; the state pointers are accepted only through the common
 * `Elasticity` interface.
 *
 * @see NeoHookeElasticity
 *
 * @author Finn Eggers
 * @date 07.08.2026
 */

#include "neo_hooke_elasticity.h"

#include "../continuum/kinematics/right_cauchy_green.h"
#include "../continuum/strain/volume_strain_green_lagrange.h"
#include "../continuum/stress/volume_stress_cauchy.h"
#include "../continuum/stress/volume_stress_pk2.h"
#include "../core/logging.h"

#include <Eigen/LU>

#include <array>
#include <cmath>

namespace fem::material {

/**
 * Constructs the compressible Neo-Hookean material and derives its infinitesimal
 * elastic moduli.
 *
 * The potential parameters must be positive. They define
 *
 *     mu     = 2 C10
 *     K      = 2 / D1
 *     lambda = K - 2 mu / 3,
 *
 * which are reused by the linearized response and plane-stress initial guesses.
 *
 * @param c10_in Isochoric energy coefficient.
 * @param d1_in Volumetric penalty parameter.
 */
NeoHookeElasticity::NeoHookeElasticity(Precision c10_in, Precision d1_in)
    : c10(c10_in),
      d1 (d1_in) {
    logging::error(c10 > Precision(0),
        "NEO_HOOKE: C10 must be positive");
    logging::error(d1 > Precision(0),
        "NEO_HOOKE: D1 must be positive");

    // Derive the infinitesimal material constants once from the energy parameters.
    mu          = Precision(2) * c10;
    bulk        = Precision(2) / d1;
    lame_lambda = bulk - Precision(2) * mu / Precision(3);
}

/**
 * Evaluates the full three-dimensional finite-strain material response.
 *
 * Green-Lagrange strain is converted to the right Cauchy-Green tensor through
 *
 *     C = I + 2 E.
 *
 * PK2 stress is always evaluated. The analytic derivative `dS/dE` is assembled
 * only when `tangent` is non-null, which makes this overload suitable for
 * residual-only nonlinear assembly.
 *
 * @param strain Green-Lagrange strain in the material basis.
 * @param old_state Unused committed state row.
 * @param new_state Unused trial state row.
 * @param stress Second Piola-Kirchhoff stress in the material basis.
 * @param tangent Optional consistent derivative `dS/dE`.
 */
void NeoHookeElasticity::evaluate(const VolumeStrainGreenLagrange& strain,
                                  const Precision*                 old_state,
                                  Precision*                       new_state,
                                  VolumeStressPK2&                 stress,
                                  Mat6*                            tangent) const {
    (void) old_state;
    (void) new_state;

    // Convert the work-conjugate Green-Lagrange strain to its metric tensor.
    const RightCauchyGreen C = strain.right_cauchy_green();

    evaluate_full(C, stress, tangent);
}

/**
 * Evaluates the full compressible Neo-Hookean PK2 response and optional tangent.
 *
 * The stress follows from the isochoric-volumetric split
 *
 *     W = C10 (J^(-2/3) I1 - 3) + (J - 1)^2 / D1.
 *
 * With
 *
 *     J = sqrt(det(C))
 *     I1 = tr(C),
 *
 * the PK2 stress is assembled directly from `C^-1`. If tangent output is
 * requested, the stress expression is differentiated analytically column by
 * column with respect to the six engineering-Voigt Green-Lagrange components.
 * Shear basis variations contain one half in each symmetric tensor position.
 *
 * @param C Right Cauchy-Green tensor in the material basis.
 * @param stress Second Piola-Kirchhoff stress in the material basis.
 * @param tangent Optional consistent material tangent `dS/dE`.
 */
void NeoHookeElasticity::evaluate_full(const RightCauchyGreen& C,
                                       VolumeStressPK2&        stress,
                                       Mat6*                   tangent) const {
    // Validate the metric before inversion and square-root evaluation.
    const Precision det_c = C.tensor().determinant();

    logging::error(det_c > Precision(0),
        "NEO_HOOKE: non-positive right Cauchy-Green determinant");

    // Build the scalar invariants and reusable factors of the constitutive law.
    const Precision J                = C.jacobian();
    const Precision first_invariant  = C.tensor().trace();
    const Precision mean_invariant   = first_invariant / Precision(3);
    const Precision deviatoric_scale = Precision(2) * c10
                                     * std::pow(J, Precision(-2) / Precision(3));
    const Precision volumetric_scale = Precision(2) * J * (J - Precision(1)) / d1;
    const Mat3      C_inv            = C.inverse();

    // Evaluate the isochoric and volumetric PK2 stress contributions.
    stress = VolumeStressPK2(Mat3(deviatoric_scale * (Mat3::Identity() - mean_invariant * C_inv)
                                + volumetric_scale * C_inv));

    // A stress-only constitutive query stops here. This is the relevant fast path
    // for residual-only global nonlinear assembly.
    if (tangent == nullptr) {
        return;
    }

    // Differentiate the stress analytically for each independent
    // Green-Lagrange strain component.
    tangent->setZero();
    for (Index column = 0; column < 6; ++column) {
        // Construct one unit Green-Lagrange strain variation. The Voigt vector uses
        // engineering shear components, so tensor shear entries are one half.
        Mat3 dE = Mat3::Zero();

        if (column < 3) {
            dE(column, column) = Precision(1);
        } else if (column == 3) {
            dE(1, 2) = Precision(0.5);
            dE(2, 1) = Precision(0.5);
        } else if (column == 4) {
            dE(0, 2) = Precision(0.5);
            dE(2, 0) = Precision(0.5);
        } else {
            dE(0, 1) = Precision(0.5);
            dE(1, 0) = Precision(0.5);
        }

        // Differentiate C^-1 and the invariants. Because C = I + 2E,
        //
        //     dC = 2 dE
        //     d(C^-1) = -2 C^-1 dE C^-1.
        //
        // The factor two is carried explicitly by the formulas below.
        const Precision inverse_contraction = (C_inv * dE).trace();
        const Precision strain_trace        = dE.trace();
        const Mat3      inverse_derivative  = C_inv * dE * C_inv;

        // Differentiate the isochoric contribution, including the J^(-2/3)
        // scaling, I1/3 term, and inverse metric.
        const Mat3 deviatoric_derivative = deviatoric_scale * (
            -Precision(2) / Precision(3) * inverse_contraction
                * (Mat3::Identity() - mean_invariant * C_inv)
            -Precision(2) / Precision(3) * strain_trace * C_inv
            +Precision(2) * mean_invariant * inverse_derivative
        );

        // Differentiate the volumetric scale and inverse-metric factor.
        const Precision volumetric_derivative = Precision(2) * J
                                              * (Precision(2) * J - Precision(1))
                                              / d1 * inverse_contraction;
        const Mat3 dS = deviatoric_derivative
                      + volumetric_derivative * C_inv
                      - Precision(2) * volumetric_scale * inverse_derivative;

        // Store the physical-stress Voigt derivative corresponding to the current
        // engineering-strain basis direction.
        tangent->col(column) = VolumeStressPK2(dS).voigt();
    }
}

} // namespace fem::material
