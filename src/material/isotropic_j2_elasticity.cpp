/**
 * @file isotropic_j2_elasticity.cpp
 * @brief Implements isotropic associative J2 elastoplasticity.
 *
 * The implementation deliberately keeps the public material functions explicit.
 * Persistent state packing, stress reduction and tangent condensation are written
 * directly where they occur instead of being hidden behind small generic helpers.
 * This makes each constitutive entry point readable in isolation.
 *
 * The finite-strain model uses
 *
 *     F = Fe Fp
 *
 * with the exponential plastic update
 *
 *     Fp_(n+1) = exp(A) Fp_n.
 *
 * The finite-strain constitutive update is differentiated analytically,
 *
 *     C_exact = S_E - S_x R_x^-1 R_E,
 *
 * but the tangent exposed to the nonlinear global solve is its symmetric part.
 * This follows the CalculiX-style trade-off of retaining the exact stress/history
 * update while using a symmetric-indefinite global factorization. In particular
 * the matrix exponential is still differentiated by its exact spectral Frechet
 * derivative; no constitutive finite differences are used in production code.
 *
 * Tangent output follows the nullable-pointer contract of `Elasticity`. The full
 * three-dimensional constitutive path therefore omits tangent construction when
 * the caller requests stress and state only. Shells and trusses use the generic
 * plane-stress and uniaxial-stress reductions of `Elasticity`, which form the
 * three-dimensional tangent internally for their zero-stress Newton equations.
 *
 * @author Finn Eggers
 * @date 02.09.2026
 */

#include "isotropic_j2_elasticity.h"

#include "../continuum/kinematics/deformation_gradient.h"
#include "../continuum/kinematics/right_cauchy_green.h"
#include "../continuum/strain/volume_strain_green_lagrange.h"
#include "../continuum/stress/volume_stress_mandel.h"
#include "../continuum/stress/volume_stress_pk2.h"
#include "../core/logging.h"

#include <Eigen/Eigenvalues>
#include <Eigen/LU>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace fem::material {
namespace {

constexpr Index state_count = 7;
constexpr Index eqp_index   = 6;

using State      = std::array<Precision, state_count>;
using YieldPoint = IsotropicJ2Elasticity::YieldPoint;
using YieldCurve = std::vector<YieldPoint>;

#include "isotropic_j2_elasticity_utils.ipp"
#include "isotropic_j2_elasticity_finite.ipp"

} // namespace

// -----------------------------------------------------------------------------
// Material definition and capabilities
// -----------------------------------------------------------------------------

/**
 * Constructs isotropic J2 plasticity from Young's modulus and Poisson's ratio.
 *
 * Positive `E` and the open interval
 *
 *     -1 < nu < 0.5
 *
 * guarantee positive shear and bulk moduli. Plastic hardening data is appended
 * separately with `add_yield_point()`.
 *
 * @param youngs_in Young's modulus E.
 * @param poisson_in Poisson ratio nu.
 */
IsotropicJ2Elasticity::IsotropicJ2Elasticity(Precision youngs_in,
                                             Precision poisson_in)
    : youngs (youngs_in),
      poisson(poisson_in) {
    logging::error(youngs > Precision(0),
        "J2: Young's modulus must be positive");
    logging::error(poisson > Precision(-1) && poisson < Precision(0.5),
        "J2: Poisson ratio must be in (-1, 0.5)");
}

/**
 * Returns the elastic shear modulus.
 *
 *     G = E / [2 (1 + nu)].
 *
 * @return Elastic shear modulus G.
 */
Precision IsotropicJ2Elasticity::shear_modulus() const {
    return youngs / (Precision(2) * (Precision(1) + poisson));
}

/**
 * Returns the elastic bulk modulus.
 *
 *     K = E / [3 (1 - 2 nu)].
 *
 * @return Elastic bulk modulus K.
 */
Precision IsotropicJ2Elasticity::bulk_modulus() const {
    return youngs / (Precision(3) * (Precision(1) - Precision(2) * poisson));
}

/**
 * Appends one point to the tabulated isotropic hardening curve.
 *
 * Equivalent plastic strain must increase strictly and yield stress must be
 * non-decreasing. The first point is required at zero plastic strain because it
 * defines the initial yield surface.
 *
 * @param yield_stress Yield stress at the supplied plastic strain.
 * @param equivalent_plastic_strain Accumulated equivalent plastic strain.
 */
void IsotropicJ2Elasticity::add_yield_point(Precision yield_stress,
                                            Precision equivalent_plastic_strain) {
    // Validate the physical range before touching the hardening table.
    logging::error(std::isfinite(yield_stress) && yield_stress > Precision(0),
        "J2: yield stress must be finite and positive");
    logging::error(std::isfinite(equivalent_plastic_strain)
                   && equivalent_plastic_strain >= Precision(0),
        "J2: equivalent plastic strain must be finite and non-negative");

    const Precision strain_tolerance =
        Precision(100) * std::numeric_limits<Precision>::epsilon();

    if (yield_points_.empty()) {
        // The first point defines initial yield and therefore belongs at alpha = 0.
        logging::error(std::abs(equivalent_plastic_strain) <= strain_tolerance,
            "J2: first yield point must have zero equivalent plastic strain");

        // Remove harmless parser/decimal round-off from that exact initial value.
        equivalent_plastic_strain = Precision(0);
    } else {
        // Every later point must extend the existing piecewise-linear curve.
        const YieldPoint& previous = yield_points_.back();

        logging::error(equivalent_plastic_strain > previous.equivalent_plastic_strain,
            "J2: equivalent plastic strains must be added in strictly increasing order");
        logging::error(yield_stress >= previous.yield_stress,
            "J2: tabulated isotropic hardening must be non-decreasing");
    }

    yield_points_.push_back({yield_stress, equivalent_plastic_strain});
}

/**
 * Returns the hardening table exactly as supplied to the material.
 *
 * @return Piecewise-linear isotropic hardening points in ascending plastic strain.
 */
const std::vector<IsotropicJ2Elasticity::YieldPoint>&
IsotropicJ2Elasticity::get_yield_points() const {
    return yield_points_;
}

/**
 * Returns the number of persistent J2 history components.
 *
 * The state layout is
 *
 *     [Cp11, Cp22, Cp33, Cp23, Cp13, Cp12, eqp].
 *
 * @return Seven persistent scalar state components.
 */
Index IsotropicJ2Elasticity::state_size() const {
    return state_count;
}

Precision IsotropicJ2Elasticity::equivalent_plastic_strain(const Precision* state) const {
    return state[eqp_index];
}

/**
 * Initializes the undeformed, virgin material history.
 *
 * Initially
 *
 *     Fp  = I
 *     Cp  = Fp^T Fp
 *         = I
 *     eqp = 0.
 *
 * The explicit assignments document the persistent state layout at the point
 * where the state is created.
 *
 * @param state Writable material-point state row.
 */
void IsotropicJ2Elasticity::initialize_state(Precision* state) const {
    state[0] = Precision(1); // Cp11
    state[1] = Precision(1); // Cp22
    state[2] = Precision(1); // Cp33
    state[3] = Precision(0); // Cp23
    state[4] = Precision(0); // Cp13
    state[5] = Precision(0); // Cp12
    state[6] = Precision(0); // accumulated equivalent plastic strain
}

// -----------------------------------------------------------------------------
// Three-dimensional material response
// -----------------------------------------------------------------------------

/**
 * Evaluates the multiplicative finite-strain three-dimensional J2 response.
 *
 * Green-Lagrange strain supplies the total metric
 *
 *     C = I + 2 E.
 *
 * The finite return map integrates the plastic metric and returns PK2 stress.
 * Its exact analytic derivative is formed internally and symmetrized before it is
 * returned as the algorithmic tangent. This preserves the constitutive stress and
 * history update while allowing a symmetric-indefinite global solve. Tangent
 * construction is skipped for residual-only line-search assembly.
 *
 * @param strain Green-Lagrange strain in the reference material basis.
 * @param old_state Immutable committed J2 state.
 * @param new_state Optional destination for the converged trial state.
 * @param stress Second Piola-Kirchhoff stress.
 * @param tangent Optional symmetric algorithmic approximation of `dS/dE`.
 */
void IsotropicJ2Elasticity::evaluate(const VolumeStrainGreenLagrange& strain,
                                     const Precision*                 old_state,
                                     Precision*                       new_state,
                                     VolumeStressPK2&                 stress,
                                     Mat6*                            tangent) const {
    // Reconstruct a private working state directly from the committed row.
    State state{
        old_state[0],
        old_state[1],
        old_state[2],
        old_state[3],
        old_state[4],
        old_state[5],
        old_state[6]
    };

    const Precision shear = shear_modulus();
    const Precision bulk  = bulk_modulus();

    // Integrate the complete physical state regardless of whether the caller also
    // requests a tangent. This preserves identical stress/state semantics between
    // Newton and residual-only line-search evaluations.
    const FiniteResponse response = integrate_finite_strain(
        strain,
        state,
        shear,
        bulk,
        yield_points_
    );

    stress = response.stress;

    // The finite-strain algorithmic tangent is the expensive part of the response,
    // so construct it only when global assembly actually needs it.
    if (tangent != nullptr) {
        *tangent = tangent_finite(response, shear, bulk, yield_points_);
    }

    if (new_state != nullptr) {
        new_state[0] = state[0];
        new_state[1] = state[1];
        new_state[2] = state[2];
        new_state[3] = state[3];
        new_state[4] = state[4];
        new_state[5] = state[5];
        new_state[6] = state[6];
    }
}

} // namespace fem::material
