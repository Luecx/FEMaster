/**
 * @file model_compute.cpp
 * @brief Implements model-wide finite-element result recovery.
 *
 * The routines allocate result fields in their physical storage domains and
 * delegate element-specific evaluation to compiled structural elements.
 * Integration-point results use the offsets established during compilation;
 * element-nodal quantities are projected to global nodes only when required,
 * using Field::nodal_avg() to omit undefined element-local values.
 *
 * Nodal stress recovery, shell-face recovery, section-force recovery, shear
 * flow and thermal heat-flux recovery may evaluate
 * elements with OpenMP. Eigen and MKL internal threading are temporarily
 * restricted during those loops to avoid nested oversubscription. Thermal flux
 * remains in disjoint ELEMENT_NODAL storage until nodal output requests
 * averaging through Field::nodal_avg().
 *
 * @see Model
 * @see ModelData
 * @see StructuralElement
 * @see ThermalElement
 *
 * @author Finn Eggers
 * @date 19.08.2026
 */

#include "../core/config.h"
#include "../core/parallel.h"
#include "element/element_structural.h"
#include "element/element_thermal.h"
#include "model.h"

#include <utility>
#include <cmath>
#include <vector>

namespace fem::model {
namespace {

/** @brief Allocates IP stress storage, including models without integration points. */
Field create_ip_stress_field(ModelData& data, const std::string& name) {
    if (data.field_rows(FieldDomain::ELEMENT_IP) > 0)
        return data.create_field_(name, FieldDomain::ELEMENT_IP, 6, true);

    Field field;
    field.name = name;
    field.domain = FieldDomain::ELEMENT_IP;
    field.components = 6;
    field.values = FieldMatrix(0, 6);
    return field;
}

/** @brief Projects integration-point results to the requested output domain. */
Field project_stress_field(ModelData& data, Field ip, FieldDomain domain,
                           const std::string& suffix) {
    if (domain == FieldDomain::ELEMENT_IP) return ip;
    logging::error(domain == FieldDomain::ELEMENT_NODAL || domain == FieldDomain::NODE ||
                   domain == FieldDomain::ELEMENT, "Unsupported stress recovery domain");

    const bool average = domain == FieldDomain::ELEMENT;
    const auto output_domain = average ? FieldDomain::ELEMENT : FieldDomain::ELEMENT_NODAL;
    Field output = data.create_field_((average ? "ELEMENT_" : "ELEMENT_NODAL_") + suffix,
                                     output_domain, ip.components, true);
    parallel::for_index(static_cast<Index>(data.elements.size()), global_config.max_threads,
        [&](Index elem_idx, Index /*worker*/) {
            const auto& element = data.elements[elem_idx];
            if (!element) return;
            auto sel = element->as<StructuralElement>();
            if (!sel || sel->num_ip() == 0 || !ip.has_valid_row(sel->elem_ip_offset)) return;
            const auto source = static_cast<const Field&>(ip).view(sel->elem_ip_offset, sel->num_ip());
            Eigen::Map<const RowMatrix> values(source.values.data(), source.rows, source.components);
            if (average) {
                const DynamicVector weights = sel->integration_weights();
                if (weights.size() == 0) return;
                logging::error(weights.size() == source.rows && std::abs(weights.sum()) > 0,
                               "Invalid integration weights for element ", sel->label());
                const auto dest = output.view(elem_idx, 1);
                Eigen::Map<RowMatrix> result(dest.values.data(), dest.rows, dest.components);
                result = (weights.transpose() * values) / weights.sum();
            } else {
                const RowMatrix& E = sel->extrapolation_matrix();
                if (E.size() == 0) return;
                logging::error(E.rows() == sel->n_nodes() && E.cols() == source.rows,
                               "Invalid extrapolation matrix for element ", sel->label());
                const auto dest = output.view(sel->elem_nodal_offset, sel->n_nodes());
                Eigen::Map<RowMatrix> result(dest.values.data(), dest.rows, dest.components);
                result.noalias() = E * values;
            }
        }, Index(8));
    if (domain == FieldDomain::NODE) return output.nodal_avg(data, suffix);
    return output;
}
} // namespace

/**
 * Recovers stress and strain at IPs and projects to the requested domain.
 * Local views keep parallel writes disjoint. The default result remains element-nodal.
 *
 * @param displacement Global nodal displacement field used for recovery.
 * @param linearization Displacement expansion state; null denotes zero.
 * @return Element-nodal stress and strain fields.
 */
std::tuple<Field, Field> Model::compute_stress(
    Field&       target_displacement,
    const Field* target_temperature,
    const Field* base_displacement,
    const Field* base_temperature,
    FieldDomain  domain
) {
    const Index element_count = static_cast<Index>(_data->elements.size());
    Field stress = create_ip_stress_field(*_data, "ELEMENT_IP_STRESS");
    Field strain = create_ip_stress_field(*_data, "ELEMENT_IP_STRAIN");

    parallel::for_index(element_count, global_config.max_threads,
        [&](Index elem_idx, Index /*worker*/) {
            const auto& element = _data->elements[elem_idx];
            if (!element) return;
            auto sel = element->as<StructuralElement>();
            if (!sel || sel->num_ip() == 0) return;
            sel->compute_stress_strain(
                strain.view(sel->elem_ip_offset, sel->num_ip()),
                stress.view(sel->elem_ip_offset, sel->num_ip()),
                target_displacement, target_temperature, Precision(0),
                base_displacement, base_temperature);
        }, Index(8));

    return {project_stress_field(*_data, std::move(stress), domain, "STRESS"),
            project_stress_field(*_data, std::move(strain), domain, "STRAIN")};
}

/**
 * Recovers accumulated equivalent plastic strain at element nodes.
 *
 * Supporting structural elements read PEEQ directly from accepted constitutive
 * history and write one scalar value per element node. Solid and shell
 * formulations perform their integration-point extrapolation before this
 * model-level operation. The compiled element-nodal offsets keep those writes
 * disjoint until a nodal projection is explicitly requested.
 *
 * Elements without a PEEQ-capable material or formulation retain NaN and do
 * not dilute the nodal average.
 *
 * @return Scalar ELEMENT_NODAL field named PEEQ.
 */
Field Model::compute_peeq_element_nodal() {
    // Validate and access the compiled element-nodal enumeration
    logging::error(_data->element_nodal_offsets != nullptr,
        "element nodal offset field has not been initialized");

    const Index element_count = static_cast<Index>(_data->elements.size());

    // Unsupported element-local PEEQ rows remain unwritten (NaN)
    Field element_peeq = _data->create_field_("ELEMENT_NODAL_PEEQ", FieldDomain::ELEMENT_NODAL, 1);

    // Let each structural formulation recover accepted material history locally
    parallel::for_index(element_count, global_config.max_threads,
        [&](Index elem_idx, Index /*worker*/) {
            const auto& element = _data->elements[elem_idx];
            if (!element) return;

            if (auto sel = element->as<StructuralElement>()) {
                sel->compute_peeq(element_peeq);
            }
        }, Index(8));

    // Keep unaveraged material-history results for optional nodal projection
    return element_peeq;
}

/**
 * Retains the existing direct nodal PEEQ API for model callers.
 */
Field Model::compute_peeq_nodal() {
    return compute_peeq_element_nodal().nodal_avg(*_data, "PEEQ");
}

/**
 * Recovers shell face stress at in-plane IPs and projects each face independently.
 * Non-shell structural elements retain the same response for both fields.
 *
 * @param displacement Global nodal displacement field used for recovery.
 * @param linearization Displacement expansion state; null denotes zero.
 * @return Element-nodal top and bottom stress fields.
 */
std::tuple<Field, Field> Model::compute_stress_top_bot(
    Field&       target_displacement,
    const Field* target_temperature,
    const Field* base_displacement,
    const Field* base_temperature,
    FieldDomain  domain
) {
    const Index element_count = static_cast<Index>(_data->elements.size());
    Field top = create_ip_stress_field(*_data, "ELEMENT_IP_STRESS_TOP");
    Field bot = create_ip_stress_field(*_data, "ELEMENT_IP_STRESS_BOT");

    parallel::for_index(element_count, global_config.max_threads,
        [&](Index elem_idx, Index /*worker*/) {
            const auto& element = _data->elements[elem_idx];
            if (!element) return;
            auto sel = element->as<StructuralElement>();
            if (!sel || sel->num_ip() == 0) return;
            sel->compute_stress_strain({},
                bot.view(sel->elem_ip_offset, sel->num_ip()),
                target_displacement, target_temperature, Precision(-1),
                base_displacement, base_temperature);
            sel->compute_stress_strain({},
                top.view(sel->elem_ip_offset, sel->num_ip()),
                target_displacement, target_temperature, Precision(1),
                base_displacement, base_temperature);
        }, Index(8));

    return {project_stress_field(*_data, std::move(top), domain, "STRESS_TOP"),
            project_stress_field(*_data, std::move(bot), domain, "STRESS_BOT")};
}

/**
 * Computes one scalar compliance value for every compiled element.
 *
 * Structural formulations write their displacement-dependent compliance into
 * the row addressed by the dense element identifier. Non-structural or null
 * element slots retain zero.
 *
 * @param displacement Global nodal displacement field.
 * @return Scalar `ELEMENT`-domain compliance field.
 */
Field Model::compute_compliance(Field& displacement) {
    // Allocate the element-domain result with zeros for unsupported entities
    Field compliance = _data->create_field_("COMPLIANCE", FieldDomain::ELEMENT, 1, false);
    compliance.set_zero();

    // Delegate compliance evaluation to every structural element
    for (auto& el : _data->elements) {
        if (!el) continue;
        if (auto sel = el->as<StructuralElement>()) {
            sel->compute_compliance(displacement, compliance);
        }
    }
    return compliance;
}

/**
 * Computes compliance derivatives with respect to material orientation angles.
 *
 * Every structural element writes its three orientation-gradient components to
 * its dense element row. Elements that do not implement an orientation
 * sensitivity leave the initialized zero row unchanged.
 *
 * @param displacement Global nodal displacement field.
 * @return Three-component `ELEMENT`-domain orientation-gradient field.
 */
Field Model::compute_compliance_angle_derivative(Field& displacement) {
    // Allocate the element-domain orientation gradient
    Field results = _data->create_field_("ORIENTATION_GRAD", FieldDomain::ELEMENT, 3, false);
    results.set_zero();

    // Delegate sensitivity evaluation to every structural element
    for (auto& el : _data->elements) {
        if (!el) continue;
        if (auto sel = el->as<StructuralElement>()) {
            sel->compute_compliance_angle_derivative(displacement, results);
        }
    }
    return results;
}

/**
 * Computes the physical measure represented by every structural element.
 *
 * The formulation-specific `volume()` operation supplies the relevant scalar
 * element measure and stores it at the dense element identifier. Unsupported or
 * null entities retain zero.
 *
 * @return Scalar `ELEMENT`-domain volume field.
 */
Field Model::compute_volumes() {
    // Allocate the element-domain physical measure field
    Field volumes = _data->create_field_("VOLUME", FieldDomain::ELEMENT, 1, false);
    volumes.set_zero();

    // Evaluate the physical measure of every compiled structural element
    for (auto& el : _data->elements) {
        if (!el) continue;
        if (auto sel = el->as<StructuralElement>()) {
            volumes(el->elem_id) = sel->volume();
        }
    }
    return volumes;
}

/**
 * Recovers local section forces and moments at element nodes.
 *
 * Beams, trusses and shells write into the same two fields: six section
 * forces and three section moments per element-local node. The meaning of the
 * components depends on the formulation (see StructuralElement). Rows of
 * unsupported elements remain NaN so nodal projection excludes them.
 *
 * @param target_displacement Requested nodal displacement state.
 * @param target_temperature Requested nodal temperature state.
 * @param base_displacement Base displacement state; null denotes zero.
 * @param base_temperature Base temperature state; null denotes stress-free temperature.
 * @return Six-component force and three-component moment ELEMENT_NODAL fields.
 */
std::tuple<Field, Field> Model::compute_section_forces(
    Field&       target_displacement,
    const Field* target_temperature,
    const Field* base_displacement,
    const Field* base_temperature
) {
    logging::error(_data->element_nodal_offsets != nullptr,
        "Model: element-nodal offsets are required for section forces");

    const Index element_count = static_cast<Index>(_data->elements.size());

    Field forces  = _data->create_field_("SECTION_FORCES" , FieldDomain::ELEMENT_NODAL, 6);
    Field moments = _data->create_field_("SECTION_MOMENTS", FieldDomain::ELEMENT_NODAL, 3);

    // Each element writes a disjoint segment; no global nodal reduction is needed
    parallel::for_index(element_count, global_config.max_threads,
        [&](Index elem_idx, Index /*worker*/) {
            const auto& element = _data->elements[elem_idx];
            if (!element) return;
            if (auto sel = element->as<StructuralElement>()) {
                sel->compute_section_forces(
                    forces, moments,
                    target_displacement, target_temperature,
                    base_displacement, base_temperature);
            }
        }, Index(8));

    return {std::move(forces), std::move(moments)};
}

/**
 * Recovers scalar shear flow at element nodes.
 *
 * Supporting structural formulations write one shear-flow value into every
 * element-local nodal row addressed by the compiled offset field. Parallel
 * element evaluation uses the same nested-thread suppression as the other
 * element-nodal recovery operations.
 *
 * @param displacement Global nodal displacement field used for recovery.
 * @return Scalar `ELEMENT_NODAL` shear-flow field.
 */
Field Model::compute_shear_flow(Field& displacement) {
    // Validate and access the compiled element-nodal enumeration
    logging::error(_data->element_nodal_offsets != nullptr,
        "element nodal offset field has not been initialized");

    const Index element_count       = static_cast<Index>(_data->elements.size());

    // Keep unsupported element rows as NaN rather than diluting nodal averages.
    // Supported shear-flow formulations write their own element-local rows.
    Field shear_flow = _data->create_field_("SHEAR_FLOW", FieldDomain::ELEMENT_NODAL, 1);

    // Recover shear flow into each element's disjoint nodal row range
    parallel::for_index(element_count, global_config.max_threads,
        [&](Index elem_idx, Index /*worker*/) {
            auto el = _data->elements[elem_idx];
            if (!el) return;
            if (auto sel = el->as<StructuralElement>()) {
                sel->compute_shear_flow(shear_flow, displacement);
            }
        }, Index(32));

    return shear_flow;
}

/**
 * Recovers conductive heat flux as an element-nodal result field.
 *
 * Each thermal element first produces one heat-flux vector per local node in its
 * disjoint `ELEMENT_NODAL` row range. How those values are obtained is owned by
 * the concrete formulation: solid elements evaluate Fourier's law at their
 * integration points and apply their topology-specific extrapolation matrix,
 * while other thermal formulations may evaluate the gradient directly at their
 * nodes when that is their natural recovery scheme.
 *
 * Element recovery is parallel because no two elements write the same
 * `ELEMENT_NODAL` rows. As with stress recovery, the caller decides whether
 * to preserve these discontinuous values or project them onto shared nodes
 * using `Field::nodal_avg()`.
 *
 * No model-wide integration-point heat-flux field is created or exported.
 *
 * @param temperature Scalar global nodal temperature field.
 * @return Three-component `ELEMENT_NODAL` heat-flux field.
 */
Field Model::compute_heat_flux(const Field& temperature) {
    // Validate the scalar primary field and compiled element-nodal enumeration
    // required by the parallel local recovery path.
    logging::error(temperature.domain == FieldDomain::NODE,
        "Model: temperature field must use the NODE domain");
    logging::error(temperature.components == 1,
        "Model: temperature field must have exactly one component");
    logging::error(temperature.rows == _data->field_rows(FieldDomain::NODE),
        "Model: temperature field does not match the compiled nodal domain");
    logging::error(_data->element_nodal_offsets != nullptr,
        "Model: element nodal offsets are not initialized");

    const Index element_count = static_cast<Index>(_data->elements.size());

    // Thermal elements write their values; unsupported rows remain NaN
    Field element_heat_flux = _data->create_field_("ELEMENT_NODAL_HEAT_FLUX", FieldDomain::ELEMENT_NODAL, 3);

    // Recover each thermal element into its disjoint element-nodal field range
    parallel::for_index(element_count, global_config.max_threads,
        [&](Index elem_idx, Index /*worker*/) {
            const auto& element = _data->elements[elem_idx];
            if (!element) {
                return;
            }

            if (auto* thermal = element->as<ThermalElement>()) {
                thermal->compute_heat_flux(element_heat_flux, temperature);
            }
        }, Index(8));


    // Preserve the discontinuous element-local values for output selection
    return element_heat_flux;
}


}
