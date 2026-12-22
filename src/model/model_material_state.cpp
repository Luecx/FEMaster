/**
 * @file model_material_state.cpp
 * @brief Implements model-wide material-point state layout and initialization.
 *
 * Constitutive history is stored in one field per state (old/new) whose layout
 * extends the material-point layout by one level: [element, ip, mp, value].
 * Every material point owns exactly the state values of its elastic law, so
 * stateless material points own no storage at all.
 *
 * This file only defines the layout and initial value of that storage. Trial,
 * committed and rollback semantics during nonlinear solution remain the
 * responsibility of the nonlinear state manager and the constitutive
 * evaluation workflow.
 *
 * @see Model
 * @see material::Elasticity
 * @see loadcase::tools::NonlinearStateManager
 *
 * @author Finn Eggers
 * @date 07.08.2026
 */

#include "model.h"

#include "../core/logging.h"
#include "../material/elasticity.h"

namespace fem::model {

/**
 * @brief Builds the layout of the material state fields.
 *
 * Starts from the shared ELEMENT_MP layout [element, ip, mp] and splits every
 * material point into its state values,
 *
 *     values(e, ip, mp) = section(e).material_state_size(mp),
 *
 * in the leaf order of the material-point layout. Elements without a section
 * own no state values. The state fields use one scalar component per leaf, so
 * `field.view(e)[ip][mp]` covers exactly the state of one material point.
 *
 * @return FieldLayout::Ptr Layout [element, ip, mp, value] of the state fields.
 */
FieldLayout::Ptr Model::material_state_layout() const {
    // state values of every material point in layout order
    std::vector<Index> values;
    values.reserve(_data->field_rows(FieldDomain::ELEMENT_MP));

    for (const auto& element : _data->elements) {
        if (!element) continue;

        for (Index ip = 0; ip < element->num_ip(); ++ip) {
            for (Index mp = 0; mp < element->num_mp_per_ip(); ++mp) {
                values.push_back(element->_section ? element->_section->material_state_size(mp) : 0);
            }
        }
    }

    // material-point layout with one more level for the state values
    auto layout = std::make_shared<FieldLayout>(*_data->layout(FieldDomain::ELEMENT_MP));
    layout->split(values);
    return layout;
}

/**
 * @brief Initializes every material-point state in a material state field.
 *
 * The field must use the layout of material_state_layout(). All storage is
 * cleared first. The section of every element then writes the reference
 * history of each of its material points; it resolves which material owns a
 * material point. Material points without history own no values and are left
 * untouched.
 *
 * @param state Model-wide material-point history field to initialize in place.
 */
void Model::initialize_material_state(Field& state) const {
    // Validate the field domain and its layout
    logging::error(state.domain == FieldDomain::ELEMENT_MP,
        "Material state field must use ELEMENT_MP domain");
    logging::error(*state.layout() == *material_state_layout(),
        "Material state field does not match the material state layout");

    // Establish a deterministic zero state
    state.set_zero();

    // Initialize the constitutive state of every represented material point
    for (const auto& element : _data->elements) {
        if (!element || !element->_section) continue;

        for (Index ip = 0; ip < element->num_ip(); ++ip) {
            for (Index mp = 0; mp < element->num_mp_per_ip(); ++mp) {
                element->_section->initialize_material_state(mp, element->material_state(state, ip, mp));
            }
        }
    }
}

} // namespace fem::model
