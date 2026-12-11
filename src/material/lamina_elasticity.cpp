/**
 * @file lamina_elasticity.cpp
 * @brief Implements orthotropic plane-stress elasticity for shell laminae.
 *
 * The missing thickness-normal constants are supplied by an auxiliary,
 * uncoupled orthotropic extension. Plane-stress condensation recovers the
 * original lamina response without a material-specific evaluation override.
 *
 * @see LaminaElasticity
 *
 * @author Finn Eggers
 * @date 24.11.2026
 */

#include "lamina_elasticity.h"

#include "../core/logging.h"

namespace fem::material {

/**
 * Constructs lamina elasticity from in-plane engineering constants.
 *
 * Stability of the plane-stress tangent requires positive moduli and
 * `nu12^2 E2/E1 < 1`.
 *
 * @param E1 Young's modulus along material direction 1.
 * @param E2 Young's modulus along material direction 2.
 * @param nu12 Poisson ratio for loading in direction 1 and contraction in 2.
 * @param G12 Engineering shear modulus in the 1-2 plane.
 * @param G13 Engineering shear modulus in the 1-3 plane.
 * @param G23 Engineering shear modulus in the 2-3 plane.
 */
LaminaElasticity::LaminaElasticity(
    Precision E1,
    Precision E2,
    Precision nu12,
    Precision G12,
    Precision G13,
    Precision G23
) : OrthotropicElasticity(E1, E2, E2, nu12, 0, 0, G12, G13, G23) {
    logging::error(E1 > Precision(0) && E2 > Precision(0),
        "LaminaElasticity: E1 and E2 must be positive");
    logging::error(G12 > Precision(0) && G13 > Precision(0) && G23 > Precision(0),
        "LaminaElasticity: G12, G13 and G23 must be positive");
    logging::error(nu12 * nu12 * E2 / E1 < Precision(1),
        "LaminaElasticity: nu12^2 E2/E1 must be smaller than 1");
}


} // namespace fem::material
