/**
 * @file model_data.cpp
 * @brief Implements field layouts and element-local enumeration.
 *
 * The implementation builds the shared layouts of the element domains from the
 * compiled assembly data and manages named and temporary fields on them.
 *
 * Element formulations own the number and ordering of their local nodes,
 * integration points and material points. `ModelData` arranges those local
 * counts into layouts and records the layout entry on every element.
 *
 * @see ModelData
 * @see Field
 * @see ElementInterface
 *
 * @author Finn Eggers
 * @date 19.08.2026
 */

#include "model_data.h"
#include "element/element.h"

namespace fem::model {

/**
 * @brief Returns the shared layout of one model field domain.
 *
 * NODE fields share the layout of the position field, one entry per compiled
 * node. The element domains use the layouts built by
 * initialize_element_enumeration(), which therefore must have completed. The
 * unknown domain has no layout and is rejected explicitly.
 *
 * @param domain Physical entity associated with each requested field row.
 * @return FieldLayout::Ptr Shared layout of the domain.
 */
FieldLayout::Ptr ModelData::layout(FieldDomain domain) const {
    // layouts of the element domains exist only after enumeration
    const bool enumerated = element_layout != nullptr;

    switch (domain) {
        case FieldDomain::UNKNOWN:
            logging::error(false,
                "ModelData: UNKNOWN fields have no layout");
            return nullptr;
        case FieldDomain::NODE:
            logging::error(state.positions != nullptr,
                "ModelData: POSITION field is not initialized");
            return state.positions->layout();
        case FieldDomain::ELEMENT:
            logging::error(enumerated,
                "ModelData: element layouts are not initialized");
            return element_layout;
        case FieldDomain::ELEMENT_NODAL:
            logging::error(enumerated,
                "ModelData: element layouts are not initialized");
            return element_nodal_layout;
        case FieldDomain::ELEMENT_IP:
            logging::error(enumerated,
                "ModelData: element layouts are not initialized");
            return element_ip_layout;
        case FieldDomain::ELEMENT_MP:
            logging::error(enumerated,
                "ModelData: element layouts are not initialized");
            return element_mp_layout;
    }

    logging::error(false,
        "ModelData: unknown field domain");
    return nullptr;
}

/**
 * @brief Returns the number of rows of one model field domain.
 *
 * Rows are the leaves of the domain layout.
 *
 * @param domain Physical entity associated with each requested field row.
 * @return Index Total number of rows required for the domain.
 */
Index ModelData::field_rows(FieldDomain domain) const {
    return layout(domain)->leaves();
}

/**
 * @brief Builds the shared layouts of all element domains.
 *
 * Every dense element is one entry on the outermost level, in the order of
 * `elements`, so a dense element's entry equals its id. The layouts are
 *
 *     ELEMENT       = [element]
 *     ELEMENT_NODAL = [element, node]       with n_nodes() nodes
 *     ELEMENT_IP    = [element, ip]         with num_ip() points
 *     ELEMENT_MP    = [element, ip, mp]     with num_mp_per_ip() points per ip
 *
 * Null element slots own no rows. Auxiliary point elements are appended behind
 * the dense elements in the ELEMENT_NODAL layout only; they own no integration
 * or material points. Since POINTMASS commands create them after compile(), the
 * parser enumerates again once they exist.
 *
 * Material-state fields are allocated lazily by Model::step_begin(), once
 * section assignments determine the constitutive state sizes. Enumerating
 * again is only allowed while no element field exists, because a changed
 * layout would invalidate such fields.
 */
void ModelData::initialize_element_enumeration() {
    // Reject enumerating again once fields depend on the current layouts
    logging::error(shell_element_nodal_normals == nullptr
                && state.material_state_old    == nullptr
                && state.material_state_new    == nullptr,
        "ModelData: element enumeration cannot change after element fields exist");
    for (const auto& [field_name, field] : fields) {
        logging::error(!field || field->domain == FieldDomain::NODE
                              || field->domain == FieldDomain::ELEMENT,
            "ModelData: element enumeration cannot change after field ", field_name);
    }

    // local counts of every element and every integration point
    const Index element_count = static_cast<Index>(elements.size());
    const Index point_count   = static_cast<Index>(point_elements.size());

    std::vector<Index> nodes(element_count + point_count, 0);
    std::vector<Index> ips  (element_count, 0);
    std::vector<Index> mps  {};

    for (Index entry = 0; entry < element_count; ++entry) {
        const auto& element = elements[entry];
        if (!element) continue;

        element->field_entry = entry;
        nodes[entry]         = element->n_nodes();
        ips  [entry]         = element->num_ip();
    }

    // point elements follow the dense elements in the element-nodal layout
    for (Index point = 0; point < point_count; ++point) {
        const auto& element = point_elements[point];
        if (!element) continue;

        element->field_entry         = element_count + point;
        nodes[element_count + point] = element->n_nodes();
    }

    // material points of every integration point, in element order
    for (const auto& element : elements) {
        if (!element) continue;
        mps.insert(mps.end(), element->num_ip(), element->num_mp_per_ip());
    }

    // shared layouts of the element domains
    auto nodal_layout = std::make_shared<FieldLayout>(element_count + point_count);
    auto ip_layout    = std::make_shared<FieldLayout>(element_count);
    auto mp_layout    = std::make_shared<FieldLayout>(element_count);

    nodal_layout->split(nodes);
    ip_layout   ->split(ips);
    mp_layout   ->split(ips).split(mps);

    element_layout       = std::make_shared<const FieldLayout>(element_count);
    element_nodal_layout = std::move(nodal_layout);
    element_ip_layout    = std::move(ip_layout);
    element_mp_layout    = std::move(mp_layout);

    // Material history is initialized after sections are assigned, immediately
    // before the first element evaluation in Model::step_begin().
}

bool ModelData::has_field(const std::string& name) const {
    return fields.find(name) != fields.end();
}

Field::Ptr ModelData::get_field(const std::string& name) const {
    const auto it = fields.find(name);
    return it == fields.end() ? nullptr : it->second;
}

/**
 * Creates or retrieves a field on the shared layout of its domain.
 *
 * Registered creation first searches the global field dictionary. A matching
 * field is returned unchanged after its domain and component count have been
 * validated; `fill_nan` is not reapplied to existing storage. Otherwise a new
 * field is allocated on `layout(domain)`, optionally initialized with
 * NaN and inserted into the registry when requested.
 *
 * Unregistered fields remain independently owned by the returned shared pointer
 * and may use a diagnostic name already present in the registry.
 *
 * @param name Non-empty field name.
 * @param domain Physical entity associated with each field row.
 * @param components Number of scalar components stored per row.
 * @param fill_nan Initializes newly allocated storage with NaN when true.
 * @param reg Reuses and registers the field by name when true.
 * @return Shared pointer to the compatible existing or newly allocated field.
 */
Field::Ptr ModelData::create_field(const std::string& name,
                                   FieldDomain        domain,
                                   Index              components,
                                   bool               fill_nan,
                                   bool               reg) {
    // Validate the field identity before registry lookup or allocation
    logging::error(!name.empty(),
        "Field name cannot be empty");

    // Reuse registered storage only when its physical layout is compatible
    if (reg) {
        const auto it = fields.find(name);
        if (it != fields.end()) {
            const auto& field = it->second;
            logging::error(field->domain == domain,
                "Field '", name, "': domain mismatch");
            logging::error(field->components() == components,
                "Field '", name, "': components mismatch");
            return field;
        }
    }

    // Allocate and initialize storage on the shared domain layout
    auto field = std::make_shared<Field>(name, domain, layout(domain), components);
    if (fill_nan) {
        field->fill_nan();
    }

    // Publish named persistent fields while leaving temporary fields independent
    if (reg) {
        fields.emplace(name, field);
    }
    return field;
}

/**
 * Creates an unregistered field value on the shared layout of its domain.
 *
 * This value-returning variant always allocates independent temporary storage
 * and never consults or modifies the named field registry. A domain without
 * rows yields an empty field that keeps name, domain and component count.
 *
 * @param name Non-empty diagnostic field name.
 * @param domain Physical entity associated with each field row.
 * @param components Number of scalar components stored per row.
 * @param fill_nan Initializes the field with NaN when true.
 * @return Independently owned field value.
 */
Field ModelData::create_field_(const std::string& name,
                               FieldDomain        domain,
                               Index              components,
                               bool               fill_nan) const {
    // Validate and allocate temporary storage from the requested domain
    logging::error(!name.empty(),
        "Field name cannot be empty");

    // Domains without rows, e.g. ELEMENT_IP without integration points, yield
    // an empty field with the requested layout
    Field field{name, domain, layout(domain), components};

    // Preserve zero initialization unless an undefined NaN field was requested
    if (fill_nan) {
        field.fill_nan();
    }
    return field;
}


} // namespace fem::model
