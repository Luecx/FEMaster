/**
 * @file    section.cpp
 * @brief   Implements the material point access of the section base class.
 *
 * Sections hide which material owns a material point. Model and elements only
 * ask the section to initialize states, read plastic history or evaluate the
 * free thermal strain.
 *
 * @see     src/section/section.h
 *
 * @author  Finn Eggers
 * @date    28.04.2026
 */

#include "section.h"

#include "../material/isotropic_j2_elasticity.h"

#include <algorithm>

namespace fem {

/**
 * @brief Writes the reference constitutive state of one material point.
 *
 * Resolves the material of the material point and lets its elasticity write
 * the initial history values. Materials without elasticity or without history
 * leave the state untouched.
 *
 * @param mp    Element-local material point index.
 * @param state First component of the state row of this material point.
 */
void Section::initialize_material_state(Index mp, Precision* state) const {
    // material owning this material point
    const auto material = material_at(mp);
    if (!material || !material->has_elasticity()) return;

    // let the constitutive law write its reference history
    material->elasticity()->initialize_state(state);
}

/**
 * @brief Reads the accumulated equivalent plastic strain of one material point.
 *
 * Only J2 plasticity stores plastic history. All other materials return zero.
 *
 * @param mp    Element-local material point index.
 * @param state First component of the state row of this material point.
 * @return Precision Equivalent plastic strain, zero without plastic history.
 */
Precision Section::equivalent_plastic_strain(Index mp, const Precision* state) const {
    // material owning this material point
    const auto material = material_at(mp);
    if (!material || !material->has_elasticity()) return Precision(0);

    // only J2 plasticity carries an equivalent plastic strain
    const auto* j2 = material->elasticity()->as<material::IsotropicJ2Elasticity>();
    return j2 ? j2->equivalent_plastic_strain(state) : Precision(0);
}

/**
 * @brief Returns the largest constitutive state width of all material points.
 *
 * Sizes the model-wide ELEMENT_MP state field. Material points without
 * elasticity need no state and count as zero.
 *
 * @return Index Maximum state size over all material points of the section.
 */
Index Section::material_state_size() const {
    Index maximum_size = 0;
    for (Index mp = 0; mp < num_mp_per_ip(); ++mp) {
        // state width of the material owning this material point
        const auto material = material_at(mp);
        if (!material || !material->has_elasticity()) continue;

        maximum_size = std::max(maximum_size, material->elasticity()->state_size());
    }
    return maximum_size;
}

/**
 * @brief Checks whether any material point stores plastic history.
 *
 * Layered sections may combine J2 and elastic materials, so every material
 * point is checked.
 *
 * @return bool True if at least one material point uses J2 plasticity.
 */
bool Section::has_plasticity() const {
    for (Index mp = 0; mp < num_mp_per_ip(); ++mp) {
        // only J2 plasticity carries plastic history
        const auto material = material_at(mp);
        if (material && material->has_elasticity()
            && material->elasticity()->as<material::IsotropicJ2Elasticity>()) return true;
    }
    return false;
}

/**
 * @brief Evaluates the free thermal strain at a temperature.
 *
 * The free expansion is isotropic and linear in the temperature difference:
 *
 *     eps_th = alpha * (T - T0)
 *
 * with the expansion coefficient alpha and the reference temperature T0. The
 * first material point represents the section; sections with several materials
 * must ensure that all of them share one expansion law.
 *
 * @param temperature Temperature T at the evaluation point.
 * @return Precision Free thermal strain, zero without thermal expansion.
 */
Precision Section::thermal_strain(Precision temperature) const {
    // material representing the common expansion law
    const auto material = material_at(0);
    if (!material || !material->has_thermal_expansion()) return Precision(0);

    // linear free expansion relative to the reference temperature
    return material->get_thermal_expansion()
         * (temperature - material->get_thermal_zero_temperature());
}

/**
 * @brief Returns the material owning one material point.
 *
 * Single-material sections use their one material for every material point.
 *
 * @param mp Element-local material point index; unused.
 * @return material::Material::Ptr Section material.
 */
material::Material::Ptr Section::material_at(Index mp) const {
    (void) mp;
    return material_;
}

} // namespace fem
