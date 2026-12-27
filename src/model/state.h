/**
 * @file state.h
 * @brief Declares one self-contained state of the solution fields.
 *
 * A State describes exactly one configuration. It is owned by the running
 * analysis and passed to the elements, it is never stored in `ModelData`.
 * Accepted and trial configurations are two State objects.
 *
 * @see StructuralElement::evaluate
 * @see loadcase::LoadCase
 *
 * @author Finn Eggers
 * @date 27.12.2026
 */

#pragma once

#include "../data/field.h"

#include <memory>
#include <utility>

namespace fem::model {

/**
 * @brief Displacement, temperature and material history of one configuration.
 *
 * Copies own independent displacement and material values. The temperature is
 * prescribed and never modified by an evaluation, so states share its field.
 * Two states with the same temperature handle have the same temperature.
 *
 * The material history belongs to the displacement and temperature of the same
 * object. States that are only reached by linear continuation carry no history,
 * because a constitutive history cannot be continued linearly.
 */
struct State {
    // Total nodal displacements and rotations relative to the reference geometry
    Field displacement;

    // Nodal temperature, null denotes the stress-free temperature of the material
    std::shared_ptr<const Field> temperature = nullptr;

    // Constitutive history in the layout [element, ip, mp, value]
    Field material;

    // State at zero displacement with the history of this state
    [[nodiscard]] State reference(std::shared_ptr<const Field> reference_temperature = nullptr) const {
        State result = *this;
        result.displacement.set_zero();
        result.temperature = std::move(reference_temperature);
        return result;
    }
};

} // namespace fem::model
