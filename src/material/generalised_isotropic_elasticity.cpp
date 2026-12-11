/**
 * @file generalised_isotropic_elasticity.cpp
 * @brief Implements generalized isotropic linear elasticity.
 *
 * Constant constitutive tangents combine isotropic normal coupling with the
 * independently prescribed engineering shear modulus. Constitutive evaluation
 * maps Green-Lagrange strain to work-conjugate PK2 stress; linearized callers
 * apply the same constant tangent to strain increments about the base state.
 *
 * @see GeneralisedIsotropicElasticity
 *
 * @author Finn Eggers
 * @date 07.08.2026
 */

#include "generalised_isotropic_elasticity.h"

#include "../continuum/strain/volume_strain_green_lagrange.h"
#include "../continuum/stress/volume_stress_cauchy.h"
#include "../continuum/stress/volume_stress_pk2.h"
#include "../core/logging.h"

namespace fem::material {

/**
 * Constructs generalized isotropic elasticity from independent normal and
 * shear parameters.
 *
 * Young's modulus and Poisson's ratio satisfy the ordinary isotropic stability
 * interval, while the separately prescribed engineering shear modulus must be
 * positive.
 *
 * @param youngs_in Young's modulus controlling normal response.
 * @param poisson_in Poisson's ratio controlling normal coupling.
 * @param shear_in Independent engineering shear modulus.
 */
GeneralisedIsotropicElasticity::GeneralisedIsotropicElasticity(Precision youngs_in,
                                                               Precision poisson_in,
                                                               Precision shear_in)
    : youngs (youngs_in),
      poisson(poisson_in),
      shear  (shear_in) {
    logging::error(youngs > Precision(0),
        "GENERALISED_ISOTROPIC: Young's modulus must be positive");
    logging::error(poisson > Precision(-1) && poisson < Precision(0.5),
        "GENERALISED_ISOTROPIC: Poisson ratio must be in (-1, 0.5)");
    logging::error(shear > Precision(0),
        "GENERALISED_ISOTROPIC: shear modulus must be positive");
}

/**
 * Builds the full generalized isotropic engineering-Voigt tangent.
 *
 * The normal block is derived from Young's modulus and Poisson's ratio; all
 * three shear diagonals use the independently prescribed shear modulus.
 *
 * @return Constant six-by-six three-dimensional tangent.
 */
Mat6 GeneralisedIsotropicElasticity::volume_tangent() const {
    const Precision scalar = youngs
        / ((Precision(1) + poisson) * (Precision(1) - Precision(2) * poisson));
    const Precision c11 = (Precision(1) - poisson) * scalar;
    const Precision c12 = poisson * scalar;

    Mat6 tangent;
    tangent <<
        c11, c12, c12, Precision(0), Precision(0), Precision(0),
        c12, c11, c12, Precision(0), Precision(0), Precision(0),
        c12, c12, c11, Precision(0), Precision(0), Precision(0),
        Precision(0), Precision(0), Precision(0), shear, Precision(0), Precision(0),
        Precision(0), Precision(0), Precision(0), Precision(0), shear, Precision(0),
        Precision(0), Precision(0), Precision(0), Precision(0), Precision(0), shear;
    return tangent;
}

/**
 * Evaluates three-dimensional PK2 stress from Green-Lagrange strain.
 *
 * @param strain Green-Lagrange engineering strain vector.
 * @param old_state Unused input material-point state row.
 * @param new_state Unused output material-point state row.
 * @param stress Second Piola-Kirchhoff stress in material coordinates.
 * @param tangent Optional material derivative `dS/dE`.
 */
void GeneralisedIsotropicElasticity::evaluate(const VolumeStrainGreenLagrange& strain,
                                              const Precision*                 old_state,
                                              Precision*                       new_state,
                                              VolumeStressPK2&                 stress,
                                              Mat6*                            tangent) const {
    (void) old_state;
    (void) new_state;

    const Mat6 material_tangent = volume_tangent();
    stress = VolumeStressPK2(Vec6(material_tangent * strain.voigt()));

    if (tangent != nullptr) {
        *tangent = material_tangent;
    }
}

} // namespace fem::material
