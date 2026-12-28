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

namespace fem::model {

/**
 * @brief Solution fields and material history of one configuration.
 *
 * Copies own independent numerical values for every field. Empty fields denote
 * quantities that are not available in this configuration.
 *
 * The material history belongs to the displacement and temperature of the same
 * object. States that are only reached by linear continuation carry no history,
 * because a constitutive history cannot be continued linearly.
 */
struct State {
    // Total nodal displacements and rotations relative to the reference geometry
    Field displacement;

    // Nodal generalized velocity and acceleration (translations and rotations)
    Field velocity;
    Field acceleration;

    // Empty denotes the material stress-free temperature
    Field temperature;

    // Constitutive history in the layout [element, ip, mp, value]
    Field material;

    // State at zero displacement with the history of this state
    [[nodiscard]] State reference(const Field& reference_temperature = {}) const {
        State result;
        result.displacement = displacement;
        result.displacement.set_zero();
        result.material = material;
        result.temperature = reference_temperature;
        return result;
    }
};

} // namespace fem::model
