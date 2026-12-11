/**
 * @file isotropic_elasticity.cpp
 * @brief Implements homogeneous isotropic linear elasticity.
 *
 * The implementation constructs constant axial, plane-stress shell and
 * three-dimensional Hooke tangents. The same material operator is paired with
 * Cauchy stress for linearized kinematics and second Piola-Kirchhoff stress for
 * Green-Lagrange kinematics.
 *
 * @see IsotropicElasticity
 *
 * @author Finn Eggers
 * @date 07.08.2026
 */

#include "isotropic_elasticity.h"

#include "../continuum/strain/volume_strain_green_lagrange.h"
#include "../continuum/stress/volume_stress_cauchy.h"
#include "../continuum/stress/volume_stress_pk2.h"
#include "../core/logging.h"

namespace fem::material {

/**
 * Constructs an isotropic Hooke material and derives its shear modulus.
 *
 * Positive Young's modulus and the open stability interval `-1 < nu < 0.5`
 * ensure finite positive shear and bulk stiffness.
 *
 * @param youngs_in Young's modulus.
 * @param poisson_in Poisson's ratio.
 */
IsotropicElasticity::IsotropicElasticity(Precision youngs_in, Precision poisson_in)
    : youngs (youngs_in),
      poisson(poisson_in),
      shear  (youngs_in / (Precision(2) * (Precision(1) + poisson_in))) {
    logging::error(youngs > Precision(0),
        "ISOTROPIC: Young's modulus must be positive");
    logging::error(poisson > Precision(-1) && poisson < Precision(0.5),
        "ISOTROPIC: Poisson ratio must be in (-1, 0.5)");
}

/**
 * Builds the full isotropic Hooke tangent in engineering-Voigt ordering.
 *
 * @return Constant six-by-six three-dimensional material tangent.
 */
Mat6 IsotropicElasticity::volume_tangent() const {
    const Precision scalar = youngs
        / ((Precision(1) + poisson) * (Precision(1) - Precision(2) * poisson));
    const Precision mu = Precision(1) - Precision(2) * poisson;

    Mat6 tangent;
    tangent <<
        Precision(1) - poisson, poisson, poisson, Precision(0), Precision(0), Precision(0),
        poisson, Precision(1) - poisson, poisson, Precision(0), Precision(0), Precision(0),
        poisson, poisson, Precision(1) - poisson, Precision(0), Precision(0), Precision(0),
        Precision(0), Precision(0), Precision(0), mu / Precision(2), Precision(0), Precision(0),
        Precision(0), Precision(0), Precision(0), Precision(0), mu / Precision(2), Precision(0),
        Precision(0), Precision(0), Precision(0), Precision(0), Precision(0), mu / Precision(2);
    return scalar * tangent;
}

/**
 * Evaluates three-dimensional PK2 stress from Green-Lagrange strain.
 *
 * @param strain Green-Lagrange engineering strain vector.
 * @param old_state Unused input state row; isotropic Hooke elasticity is stateless.
 * @param new_state Unused output state row.
 * @param stress Second Piola-Kirchhoff stress in material coordinates.
 * @param tangent Optional material derivative `dS/dE`.
 */
void IsotropicElasticity::evaluate(const VolumeStrainGreenLagrange& strain,
                                   const Precision*                 old_state,
                                   Precision*                       new_state,
                                   VolumeStressPK2&                 stress,
                                   Mat6*                            tangent) const {
    (void) old_state;
    (void) new_state;

    // The Saint-Venant-Kirchhoff response uses the same constant Hooke operator.
    const Mat6 material_tangent = volume_tangent();
    stress = VolumeStressPK2(Vec6(material_tangent * strain.voigt()));

    if (tangent != nullptr) {
        *tangent = material_tangent;
    }
}

} // namespace fem::material
