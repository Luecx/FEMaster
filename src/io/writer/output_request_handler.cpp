/**
 * @file output_request_handler.cpp
 * @brief Implements domain-aware lazy output recovery and frame-local caching.
 *
 * The handler first uses an exact (quantity, domain) match from its cache.
 * Selected nodal requests may recover the element-nodal representation and
 * project it with Field::nodal_avg(). Otherwise a direct switch evaluates the
 * requested physical quantity in its natural domain, recursively obtaining
 * any required primary fields. Recoveries that return multiple fields store
 * them together so subsequent requests reuse the same model evaluation.
 *
 * @see output_request_handler.h
 */

#include "output_request_handler.h"

#include "writers.h"

#include "../../core/logging.h"
#include "../../model/model.h"

#include <algorithm>
#include <utility>

namespace fem::io::writer {

void OutputRequestHandler::bind(model::Model* model) {
    model_ = model;
}

/**
 * Adds one explicit field/domain request, retaining the order of first use.
 *
 * Duplicate requests do not cause duplicate output blocks.
 */
void OutputRequestHandler::request(OutputField field, model::FieldDomain domain) {
    const auto already_requested = std::find_if(
        requests_.begin(), requests_.end(),
        [&](const OutputKey& key) { return key.field == field && key.domain == domain; });

    if (already_requested == requests_.end()) {
        requests_.push_back({field, domain});
    }
}

void OutputRequestHandler::request(std::initializer_list<OutputKey> fields) {
    for (const OutputKey& key : fields) {
        request(key.field, key.domain);
    }
}

bool OutputRequestHandler::empty() const {
    return requests_.empty();
}

void OutputRequestHandler::set_base(model::State* base) {
    base_ = base;
}

void OutputRequestHandler::set_nonlinear(bool nonlinear) {
    nonlinear_ = nonlinear;
}

void OutputRequestHandler::set_perturbation(bool perturbation) {
    perturbation_ = perturbation;
}

/**
 * Starts a new frame with an empty cache and fresh primary-field references.
 *
 * Requests persist between frames. Numeric recovery settings are scoped to
 * the owning analysis and persist for its complete run.
 */
void OutputRequestHandler::begin_frame(Precision frame_value, std::string suffix) {
    fields_.clear();
    frame_value_  = frame_value;
    frame_suffix_ = std::move(suffix);
}

/**
 * Supplies one analysis-owned field without copying its numerical values.
 *
 * The field's own domain selects its cache key. Provided data always wins
 * over an existing computed representation of the same quantity and domain.
 */
void OutputRequestHandler::provide(OutputField field, model::Field& value) {
    fields_[{field, value.domain}].provided = &value;
}

/**
 * Stores a result in its native domain, preserving directly supplied data.
 *
 * Pair recoveries such as stress/strain can populate both cache entries
 * without overwriting a primary result already provided by the analysis.
 */
void OutputRequestHandler::store(OutputField field, model::Field value) {
    auto& entry = fields_[{field, value.domain}];
    if (!entry.provided) {
        entry.computed = std::move(value);
    }
}

/**
 * Returns an existing result or computes the requested physical representation.
 *
 * Exact cache hits are returned immediately. For eligible NODE requests, the
 * ELEMENT_NODAL representation is computed first and projected only once.
 * All other requests are evaluated in their native domain by the explicit
 * numerical switch below. The switch itself expresses every dependency
 * through recursive compute() calls; no separate dependency graph is needed.
 *
 * Constitutive results are recovered about the base state of the analysis:
 *
 *     linear        r(base -> u, T)
 *     nonlinear     r(base)
 *     perturbation  r(base -> u0 + du, T) - r(base)
 *
 * No recovery changes the history of the base state.
 */
model::Field& OutputRequestHandler::compute(OutputField field, model::FieldDomain domain) {
    const OutputKey key{field, domain};

    // Reuse directly supplied and already computed values
    if (auto it = fields_.find(key); it != fields_.end()) {
        if (it->second.provided || it->second.computed.has_value()) {
            return it->second.value();
        }
    }

    logging::error(model_ != nullptr,
        "OutputRequestHandler: no model is bound");

    // Only quantities with meaningful element-nodal recovery can be averaged
    if (domain == model::FieldDomain::NODE) {
        bool project_element_nodal = false;
        switch (field) {
            case OutputField::STRESS:
            case OutputField::STRAIN:
            case OutputField::PEEQ:
            case OutputField::STRESS_TOP:
            case OutputField::STRESS_BOT:
            case OutputField::SECTION_FORCES:
            case OutputField::SECTION_MOMENTS:
            case OutputField::SHEAR_FLOW:
            case OutputField::HEAT_FLUX:
            case OutputField::STRESS_REAL:
            case OutputField::STRAIN_REAL:
            case OutputField::STRESS_IMAG:
            case OutputField::STRAIN_IMAG:
                project_element_nodal = true;
                break;
            default:
                break;
        }

        if (project_element_nodal) {
            auto& source = compute(field, model::FieldDomain::ELEMENT_NODAL);
            store(field, source.nodal_avg(*model_->_data, std::string(output_field_name(field))));
            return fields_.at(key).value();
        }
    }

    // Mode-shape labels are aliases of the displacement field of their frame
    if (field == OutputField::MODE_SHAPE || field == OutputField::BUCKLING_MODE) {
        logging::error(domain == model::FieldDomain::NODE,
            "OutputRequestHandler: mode shapes require NODE output");
        return compute(OutputField::DISPLACEMENT, model::FieldDomain::NODE);
    }

    // Enforce the actual native domain instead of silently substituting one
    switch (field) {
        case OutputField::STRESS:
        case OutputField::STRAIN:
        case OutputField::PEEQ:
        case OutputField::STRESS_TOP:
        case OutputField::STRESS_BOT:
        case OutputField::SECTION_FORCES:
        case OutputField::SECTION_MOMENTS:
        case OutputField::SHEAR_FLOW:
        case OutputField::HEAT_FLUX:
        case OutputField::STRESS_REAL:
        case OutputField::STRAIN_REAL:
        case OutputField::STRESS_IMAG:
        case OutputField::STRAIN_IMAG:
            logging::error(domain == model::FieldDomain::ELEMENT_NODAL,
                "OutputRequestHandler: field ", output_field_name(field),
                " requires ELEMENT_NODAL recovery");
            break;

        case OutputField::COMPLIANCE:
        case OutputField::VOLUME:
        case OutputField::ORIENTATION_GRAD:
            logging::error(domain == model::FieldDomain::ELEMENT,
                "OutputRequestHandler: field ", output_field_name(field),
                " requires ELEMENT output");
            break;

        // Nodal internal forces are provided; element-nodal ones are recovered
        case OutputField::INTERNAL_FORCES:
            logging::error(domain == model::FieldDomain::ELEMENT_NODAL,
                "OutputRequestHandler: field ", output_field_name(field),
                " must be provided by the analysis in the requested domain");
            break;

        default:
            logging::error(false,
                "OutputRequestHandler: field ", output_field_name(field),
                " must be provided by the analysis in the requested domain");
    }

    // Quantities without a structural state
    if (field == OutputField::VOLUME) {
        store(field, model_->compute_volumes());
        return fields_.at(key).value();
    }
    if (field == OutputField::HEAT_FLUX) {
        store(field, model_->compute_heat_flux(
            compute(OutputField::TEMPERATURE, model::FieldDomain::NODE)));
        return fields_.at(key).value();
    }

    logging::error(base_ != nullptr,
        "OutputRequestHandler: field ", output_field_name(field), " requires a base state");
    logging::error(!perturbation_ || (field != OutputField::COMPLIANCE && field != OutputField::ORIENTATION_GRAD),
        "Linear perturbation does not support compliance or orientation gradients");

    model::State& base = *base_;

    // PEEQ belongs to the history of the base state, a perturbation adds nothing
    if (field == OutputField::PEEQ) {
        auto peeq = model_->compute_peeq_element_nodal(base);
        if (perturbation_) peeq.set_zero();
        store(field, std::move(peeq));
        return fields_.at(key).value();
    }

    // Real and imaginary parts of harmonic results use their own displacement
    const bool real_part = field == OutputField::STRESS_REAL || field == OutputField::STRAIN_REAL;
    const bool imag_part = field == OutputField::STRESS_IMAG || field == OutputField::STRAIN_IMAG;

    const OutputField displacement_field = real_part ? OutputField::DISPLACEMENT_REAL
                                         : imag_part ? OutputField::DISPLACEMENT_IMAG
                                                     : OutputField::DISPLACEMENT;

    const model::Field& displacement = compute(displacement_field, model::FieldDomain::NODE);

    // Linear continuation ends at the displacement of the frame and the target
    // temperature. Nonlinear results are recovered at the base state itself.
    model::State continued;
    if (!nonlinear_) {
        continued.displacement = displacement;
        continued.temperature  = model_->_data->temperature_target
            ? *model_->_data->temperature_target
            : (model_->_data->temperature ? *model_->_data->temperature : model::Field{});

        // The frame of a perturbation holds the increment relative to the base
        if (perturbation_) continued.displacement += base.displacement;
    }
    const model::State& target = nonlinear_ ? base : continued;

    // Recover the requested quantity in the native model-defined domain
    switch (field) {
        case OutputField::STRESS:
        case OutputField::STRAIN:
        case OutputField::STRESS_REAL:
        case OutputField::STRAIN_REAL:
        case OutputField::STRESS_IMAG:
        case OutputField::STRAIN_IMAG: {
            auto [stress, strain] = model_->compute_stress(base, base, target);
            if (perturbation_) {
                auto [base_stress, base_strain] = model_->compute_stress(base, base, base);
                stress -= base_stress;
                strain -= base_strain;
            }

            store(real_part ? OutputField::STRESS_REAL : imag_part ? OutputField::STRESS_IMAG : OutputField::STRESS, std::move(stress));
            store(real_part ? OutputField::STRAIN_REAL : imag_part ? OutputField::STRAIN_IMAG : OutputField::STRAIN, std::move(strain));
            break;
        }

        case OutputField::STRESS_TOP:
        case OutputField::STRESS_BOT: {
            auto [top, bot] = model_->compute_stress_top_bot(base, base, target);
            if (perturbation_) {
                auto [base_top, base_bot] = model_->compute_stress_top_bot(base, base, base);
                top -= base_top;
                bot -= base_bot;
            }

            store(OutputField::STRESS_TOP, std::move(top));
            store(OutputField::STRESS_BOT, std::move(bot));
            break;
        }

        case OutputField::SECTION_FORCES:
        case OutputField::SECTION_MOMENTS: {
            auto [forces, moments] = model_->compute_section_forces(base, base, target);
            if (perturbation_) {
                auto [base_forces, base_moments] = model_->compute_section_forces(base, base, base);
                forces  -= base_forces;
                moments -= base_moments;
            }

            store(OutputField::SECTION_FORCES,  std::move(forces));
            store(OutputField::SECTION_MOMENTS, std::move(moments));
            break;
        }

        case OutputField::INTERNAL_FORCES: {
            auto forces = model_->_data->create_field_(
                "INTERNAL_FORCES", model::FieldDomain::ELEMENT_NODAL, 6, false);
            model_->build_internal_force(forces, base, base, target);
            if (perturbation_) {
                auto base_forces = model_->_data->create_field_(
                    "INTERNAL_FORCES", model::FieldDomain::ELEMENT_NODAL, 6, false);
                model_->build_internal_force(base_forces, base, base, base);
                forces -= base_forces;
            }

            store(field, std::move(forces));
            break;
        }

        case OutputField::SHEAR_FLOW: {
            auto flow = model_->compute_shear_flow(base, target.displacement);
            if (perturbation_) flow -= model_->compute_shear_flow(base, base.displacement);
            store(field, std::move(flow));
            break;
        }

        case OutputField::COMPLIANCE: {
            model::State reference = base.reference();
            store(field, model_->compute_compliance(reference, displacement));
            break;
        }

        case OutputField::ORIENTATION_GRAD:
            store(field, model_->compute_compliance_angle_derivative(base, displacement));
            break;

        default:
            break;
    }

    // Native recoveries must produce exactly the representation they declare
    const auto it = fields_.find(key);
    logging::error(it != fields_.end() && (it->second.provided || it->second.computed.has_value()),
        "OutputRequestHandler: recovery produced no ", output_field_name(field), " field");
    return it->second.value();
}

/**
 * Writes the requested frame fields in their explicitly selected domains.
 *
 * Keep semantic names for unique quantities. Only disambiguate element-nodal
 * output when another domain of the same quantity was explicitly requested.
 */
void OutputRequestHandler::write_frame(ResultWriters& writer, const model::ModelData* model_data) {
    for (const OutputKey& key : requests_) {
        if (output_field_is_step_field(key.field)) continue;

        model::Field& value = compute(key.field, key.domain);
        if (value.rows() == 0) continue;

        bool domain_collision = false;
        for (const OutputKey& other : requests_) {
            if (other.field == key.field && other.domain != key.domain) {
                domain_collision = true;
                break;
            }
        }
        const std::string prefix = domain_collision && key.domain == model::FieldDomain::ELEMENT_NODAL
            ? "ELEMENT_NODAL_" : "";
        const std::string name = prefix + std::string(output_field_name(key.field)) + frame_suffix_;
        const model::ModelData* data = value.domain == model::FieldDomain::UNKNOWN
            ? nullptr : model_data;

        writer.write_field(value, name, data, frame_value_);
    }
}

} // namespace fem::io::writer
