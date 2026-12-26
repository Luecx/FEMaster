#pragma once

#include "../data/field.h"

namespace fem::model {

// Mutable solution fields, separate from the model definition. Field handles
// may share ownership with the model's named field registry. Copying a State
// copies the handles, not the underlying field values.
struct State {
    // Current nodal configuration (positions and rotations), velocity and
    // temperature. Reference fields and step targets remain in ModelData.
    Field::Ptr positions   = nullptr;
    Field::Ptr velocity    = nullptr;
    Field::Ptr temperature = nullptr;

    // Committed input and trial output constitutive history. Both share the
    // [element, ip, mp, value] layout; their existing lifecycle is unchanged.
    Field::Ptr material_state_old = nullptr;
    Field::Ptr material_state_new = nullptr;
};

} // namespace fem::model
