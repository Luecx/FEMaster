/**
 * @file lamina_elasticity.h
 * @brief Declares orthotropic lamina elasticity with a decoupled thickness extension.
 *
 * The six lamina constants define a plane-stress response. The auxiliary
 * three-dimensional extension uses E3 = E2 and nu13 = nu23 = 0, so its plane-stress
 * reduction is exactly the prescribed lamina law. Thickness-normal properties
 * are not identified by the lamina data.
 *
 * @see OrthotropicElasticity
 * @see CompositeShellSection
 *
 * @author Finn Eggers
 * @date 24.11.2026
 */

#pragma once

#include "orthotropic_elasticity.h"

namespace fem::material {

/**
 * @brief Orthotropic lamina with a synthetic, uncoupled thickness stiffness.
 * The inherited three-dimensional evaluation is an auxiliary extension, not
 * a calibrated thickness-normal material law.
 */
struct LaminaElasticity : OrthotropicElasticity {
    LaminaElasticity(
        Precision E1,
        Precision E2,
        Precision nu12,
        Precision G12,
        Precision G13,
        Precision G23
    );
};

} // namespace fem::material
