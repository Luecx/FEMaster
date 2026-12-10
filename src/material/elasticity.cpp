/**
 * @file elasticity.cpp
 * @brief Implements default behavior of the elastic constitutive interface.
 *
 * The base implementation defines a stateless material-point layout and rejects
 * constitutive overloads that a concrete elasticity model has not implemented.
 *
 * @see Elasticity
 *
 * @author Finn Eggers
 * @date 07.08.2026
 */

#include "elasticity.h"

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

Index Elasticity::state_size() const {
    return 0;
}

void Elasticity::initialize_state(Precision* state) const {
    (void) state;
}

void Elasticity::evaluate(const AxialStrain&              strain,
                          const Precision*                old_state,
                          Precision*                      new_state,
                          AxialStressPK2&                 stress,
                          Precision*                      tangent) const {
    (void) strain;
    (void) old_state;
    (void) new_state;
    (void) stress;
    (void) tangent;

    logging::error(false,
        "Elasticity model does not support Green-Lagrange axial evaluation");
}

void Elasticity::evaluate(const VolumeStrain&              strain,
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
        "Elasticity model does not support Green-Lagrange volume evaluation");
}

void Elasticity::evaluate(const ShellMaterialStrain&              strain,
                          const Precision*                        old_state,
                          Precision*                              new_state,
                          ShellMaterialStressPK2&                 stress,
                          Mat5*                                   tangent) const {
    (void) strain;
    (void) old_state;
    (void) new_state;
    (void) stress;
    (void) tangent;

    logging::error(false,
        "Elasticity model does not support Green-Lagrange shell integration");
}

Precision Elasticity::shell_thickness_strain(const ShellMaterialStrain& strain,
                                             const Precision*           old_state) const {
    (void) old_state;

    // S33 = 0 with the shell material ordering [11,22,12,13,23].
    const Mat6  C = linear_volume_tangent();
    const auto& e = strain.values();
    return -(C(2, 0) * e(0) + C(2, 1) * e(1)
           + C(2, 5) * e(2) + C(2, 4) * e(3) + C(2, 3) * e(4)) / C(2, 2);
}

Mat6 Elasticity::linear_volume_tangent() const {
    logging::error(false,
        "Elasticity model does not support shell thickness recovery");
    return Mat6::Zero();
}

} // namespace fem::material
