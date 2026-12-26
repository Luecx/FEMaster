/**
 * @file element.h
 * @brief Declares the base interface implemented by all finite elements.
 *
 * Part elements are persistent semantic definitions. During `Model::compile()`
 * each instance asks the concrete element for an independent polymorphic copy,
 * then rewires only assembly-owned ids and connectivity. The virtual `copy()`
 * function is the complete cloning contract; no external type registry or
 * stored function pointer is required.
 *
 * The interface binds compiled connectivity and integration-point offsets to
 * model storage. Castable supplies checked access to concrete element families;
 * section assignment and geometric queries remain element responsibilities.
 *
 * @see ElementInterface
 * @see Castable
 * @see src/model/element/element_structural.h
 */

#pragma once

#include "../../core/castable.h"
#include "../../core/types_cls.h"
#include "../../section/section.h"
#include "../geometry/surface/surface.h"
#include "../model_data.h"

#include <string>
#include <tuple>

namespace fem::model {

/**
 * @brief Polymorphic definition and model binding shared by finite elements.
 *
 * An element stores its assembly identifier, global state offsets and a shared
 * section reference. The model-data pointer is non-owning and must remain valid
 * during evaluation. Connectivity and concrete formulation data are supplied by
 * derived elements, which implement DOF layout, dimension, integration-point
 * count and independent copying of their persistent definition.
 *
 * Element fields are accessed through the element's entry on the outermost
 * level of the shared element field layouts: `field.view(field_entry)` covers
 * exactly the element's rows, which are then addressed by local node,
 * integration-point and material-point indices. Model compilation assigns the
 * entry and binds model storage before evaluation. Geometry helpers read global node coordinates from
 * that storage; the base does not own constitutive history or solver state.
 * Castable provides mutable and const runtime access to concrete element types.
 */
struct ElementInterface : public Castable {
    // dense element id and entry on the outermost level of the element field layouts
    Index elem_id     = 0;
    Index field_entry = 0;

    Section::Ptr _section    = nullptr;
    ModelData*   _model_data = nullptr;

    explicit ElementInterface(Index elem_id_in)
        : elem_id(elem_id_in) {}

    virtual ~ElementInterface() = default;

    virtual ElDofs dofs() const       = 0;
    virtual Index  dimensions() const = 0;
    virtual Index  n_nodes() const    = 0;
    virtual Index  num_ip() const     = 0;
    virtual const Index* nodes() const = 0;

    /**
     * @brief Returns an independent copy preserving the concrete element type.
     *
     * The returned object represents the same persistent element definition as
     * the source. Runtime caches may intentionally be rebuilt instead of copied.
     * `Model::compile()` subsequently overwrites dense ids, offsets, section
     * assignment, ModelData binding and connectivity for the target Instance.
     */
    virtual ElementPtr copy() const = 0;

    virtual Index* nodes() {
        return const_cast<Index*>(static_cast<const ElementInterface*>(this)->nodes());
    }

    // material points per integration point, defined by the section
    Index num_mp_per_ip() const { return _section ? _section->num_mp_per_ip() : 1; }

    // Optional IP-to-node recovery operator (n_nodes x num_ip); empty if unsupported
    virtual const RowMatrix& extrapolation_matrix() {
        static const RowMatrix empty;
        return empty;
    }

    // Optional relative reference quadrature weights (num_ip); empty if unsupported
    virtual DynamicVector integration_weights() { return DynamicVector{}; }

    virtual SurfacePtr surface(Index) { return nullptr; }
    virtual LinePtr line(Index) { return nullptr; }

    virtual std::string type_name() const { return std::string{}; }

    // Element id as given in the input, for diagnostics. Compiled elements map
    // their dense elem_id through ModelData::element_mapping to the original
    // part-local id ("ID" or "INSTANCE.ID"). Elements without such an entry
    // (part elements before compile(), synthesized point elements) report elem_id.
    std::string label() const {
        const bool mapped = _model_data != nullptr
                         && elem_id >= 0
                         && elem_id < static_cast<Index>(_model_data->element_mapping.size())
                         && std::get<0>(_model_data->element_mapping[elem_id]) != nullptr;
        if (!mapped) return std::to_string(elem_id);

        const auto& [instance, local_id] = _model_data->element_mapping[elem_id];
        return instance->label(local_id);
    }

    Index* begin() { return nodes(); }
    Index* end() { return nodes() + n_nodes(); }
    const Index* begin() const { return nodes(); }
    const Index* end() const { return nodes() + n_nodes(); }

    // Constitutive state values of material point mp at integration point ip in
    // a material state field. Material points without history own no values.
    Precision*       material_state(Field&       state, Index ip, Index mp = 0) const { return state.view(field_entry)[ip][mp].data(); }
    const Precision* material_state(const Field& state, Index ip, Index mp = 0) const { return state.view(field_entry)[ip][mp].data(); }

    void set_section(Section::Ptr section) {
        _section = std::move(section);
    }

    material::MaterialPtr material() {
        logging::error(_section != nullptr,
            "no section assigned to element ", label());
        logging::error(_section->material_ != nullptr,
            "no material assigned to element ", label());
        return _section->material_;
    }

    Vec3 node_position(Index local_id) const {
        logging::error(_model_data != nullptr,
            "no model data assigned to element ", label());
        logging::error(_model_data->state.positions != nullptr,
            "positions field not set in model data");
        logging::error(local_id >= 0 && local_id < n_nodes(),
            "local node id ", local_id, " out of range for element ", label());
        return _model_data->state.positions->row_vec3(nodes()[local_id]);
    }
};

} // namespace fem::model
