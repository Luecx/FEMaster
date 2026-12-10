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

#include "../core/logging.h"
#include "strain/axial_strain.h"
#include "strain/shell_material_strain.h"
#include "strain/volume_strain.h"
#include "stress/axial_stress_cauchy.h"
#include "stress/axial_stress_pk2.h"
#include "stress/shell_material_stress_cauchy.h"
#include "stress/shell_material_stress_pk2.h"
#include "stress/volume_stress_cauchy.h"
#include "stress/volume_stress_pk2.h"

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
 * Builds the in-plane plane-stress tangent from isotropic normal coupling and
 * the independent engineering shear modulus.
 *
 * @return Constant tangent ordered `[11,22,12]`.
 */
Mat3 GeneralisedIsotropicElasticity::plane_stress_tangent() const {
    const Precision scalar = youngs / (Precision(1) - poisson * poisson);

    Mat3 tangent;
    tangent << scalar,           scalar * poisson, Precision(0),
               scalar * poisson, scalar,           Precision(0),
               Precision(0),     Precision(0),     shear;
    return tangent;
}

/**
 * Embeds plane-stress and transverse-shear response into shell material ordering.
 *
 * @return Constant tangent ordered `[11,22,12,13,23]`.
 */
Mat5 GeneralisedIsotropicElasticity::shell_material_tangent() const {
    Mat5 tangent = Mat5::Zero();
    tangent.template block<3, 3>(0, 0) = plane_stress_tangent();
    tangent(3, 3) = shear;
    tangent(4, 4) = shear;
    return tangent;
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
 * Evaluates axial PK2 stress from Green-Lagrange strain.
 *
 * @param strain Axial Green-Lagrange strain.
 * @param old_state Unused input material-point state row.
 * @param new_state Unused output material-point state row.
 * @param stress Axial second Piola-Kirchhoff stress.
 * @param tangent Optional constant material derivative equal to Young's modulus.
 */
void GeneralisedIsotropicElasticity::evaluate(const AxialStrain&              strain,
                                              const Precision*                old_state,
                                              Precision*                      new_state,
                                              AxialStressPK2&                 stress,
                                              Precision*                      tangent) const {
    (void) old_state;
    (void) new_state;

    stress.value() = youngs * strain.value();

    if (tangent != nullptr) {
        *tangent = youngs;
    }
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
void GeneralisedIsotropicElasticity::evaluate(const VolumeStrain&              strain,
                                              const Precision*                 old_state,
                                              Precision*                       new_state,
                                              VolumeStressPK2&                 stress,
                                              Mat6*                            tangent) const {
    (void) old_state;
    (void) new_state;

    const Mat6 material_tangent = volume_tangent();
    stress.voigt() = material_tangent * strain.voigt();

    if (tangent != nullptr) {
        *tangent = material_tangent;
    }
}

/**
 * Evaluates shell PK2 stress from five-component Green-Lagrange strain.
 *
 * @param strain Shell Green-Lagrange material strain.
 * @param old_state Unused input material-point state row.
 * @param new_state Unused output material-point state row.
 * @param stress Shell second Piola-Kirchhoff stress.
 * @param tangent Optional reduced material derivative.
 */
void GeneralisedIsotropicElasticity::evaluate(const ShellMaterialStrain&              strain,
                                              const Precision*                        old_state,
                                              Precision*                              new_state,
                                              ShellMaterialStressPK2&                 stress,
                                              Mat5*                                   tangent) const {
    (void) old_state;
    (void) new_state;

    const Mat5 material_tangent = shell_material_tangent();
    stress.values() = material_tangent * strain.values();

    if (tangent != nullptr) {
        *tangent = material_tangent;
    }
}

Precision GeneralisedIsotropicElasticity::shell_thickness_strain(const ShellMaterialStrain& strain,
                                                    const Precision*) const {
    const Mat6 C = volume_tangent();
    const auto& e = strain.values();
    return -(C(2, 0) * e(0) + C(2, 1) * e(1)
           + C(2, 5) * e(2) + C(2, 4) * e(3) + C(2, 3) * e(4)) / C(2, 2);
}

} // namespace fem::material
