/**
 * @file lamina_elasticity.cpp
 * @brief Implements orthotropic plane-stress elasticity for shell laminae.
 *
 * The lamina is only defined under plane stress. Its tangent uses the volume
 * Voigt order with zz row and column zero; the in-plane block is the orthotropic
 * plane-stress reduction and the transverse shear entries are the prescribed
 * moduli `G13` and `G23`.
 *
 * @see LaminaElasticity
 *
 * @author Finn Eggers
 * @date 24.11.2026
 */

#include "lamina_elasticity.h"

#include "../continuum/strain/volume_strain_green_lagrange.h"
#include "../continuum/stress/volume_stress_pk2.h"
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
LaminaElasticity::LaminaElasticity(Precision E1,
                                   Precision E2,
                                   Precision nu12,
                                   Precision G12,
                                   Precision G13,
                                   Precision G23)
    : E1  (E1),
      E2  (E2),
      nu12(nu12),
      G12 (G12),
      G13 (G13),
      G23 (G23) {
    logging::error(E1 > Precision(0) && E2 > Precision(0),
        "LaminaElasticity: E1 and E2 must be positive");
    logging::error(G12 > Precision(0) && G13 > Precision(0) && G23 > Precision(0),
        "LaminaElasticity: G12, G13 and G23 must be positive");
    logging::error(nu12 * nu12 * E2 / E1 < Precision(1),
        "LaminaElasticity: nu12^2 E2/E1 must be smaller than 1");
}

/**
 * Evaluates lamina plane-stress PK2 stress from Green-Lagrange strain.
 *
 * The tangent is written in the volume Voigt order [11,22,33,23,13,12]. Its
 * in-plane block is the orthotropic plane-stress reduction, the transverse
 * shear entries are the prescribed moduli, and the zz row and column are zero,
 * which is exactly the form of a condensed plane-stress tangent.
 *
 * @param strain Green-Lagrange material strain; E_zz is ignored.
 * @param old_state Unused input material-point state row.
 * @param new_state Unused output material-point state row.
 * @param stress Second Piola-Kirchhoff stress with S33 = 0.
 * @param tangent Optional condensed material derivative.
 */
void LaminaElasticity::evaluate_plane_stress(const VolumeStrainGreenLagrange& strain,
                                             const Precision*                 old_state,
                                             Precision*                       new_state,
                                             VolumeStressPK2&                 stress,
                                             Mat6*                            tangent) const {
    (void) old_state;
    (void) new_state;

    constexpr Index XX = static_cast<Index>(VolumeStress::Component::XX);
    constexpr Index YY = static_cast<Index>(VolumeStress::Component::YY);
    constexpr Index YZ = static_cast<Index>(VolumeStress::Component::YZ);
    constexpr Index XZ = static_cast<Index>(VolumeStress::Component::XZ);
    constexpr Index XY = static_cast<Index>(VolumeStress::Component::XY);

    // Reciprocal Poisson ratio and plane-stress denominator
    const Precision nu21  = nu12 * E2 / E1;
    const Precision denom = Precision(1) - nu12 * nu21;

    // Orthotropic plane-stress block, transverse shear, zz row and column zero
    Mat6 material_tangent = Mat6::Zero();
    material_tangent(XX, XX) = E1 / denom;
    material_tangent(XX, YY) = nu12 * E2 / denom;
    material_tangent(YY, XX) = nu21 * E1 / denom;
    material_tangent(YY, YY) = E2 / denom;
    material_tangent(XY, XY) = G12;
    material_tangent(XZ, XZ) = G13;
    material_tangent(YZ, YZ) = G23;

    stress = VolumeStressPK2(Vec6(material_tangent * strain.voigt()));

    if (tangent != nullptr) {
        *tangent = material_tangent;
    }
}

} // namespace fem::material
