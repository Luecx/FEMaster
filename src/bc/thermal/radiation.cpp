/**
 * @file radiation.cpp
 * @brief Implements Stefan-Boltzmann surface radiation and its consistent tangent.
 *
 * The outward heat flow
 *
 *     g_i = integral_Gamma epsilon sigma (T^4 - T_inf^4) N_i dGamma
 *
 * and its tangent
 *
 *     J_ij = integral_Gamma 4 epsilon sigma T^3 N_i N_j dGamma
 *
 * are integrated in the reference configuration at identical quadrature
 * points. Both integrals select a registered quadrature exact for the quartic
 * law, so the tangent is the exact derivative of the discrete heat flow.
 *
 * @see Radiation
 * @see model::SurfaceInterface::integrate_scalar_shape_vector
 * @see model::SurfaceInterface::integrate_scalar_shape_matrix
 *
 * @author Finn Eggers
 * @date 18.12.2026
 */

#include "radiation.h"

#include "../../core/logging.h"
#include "../../model/model_data.h"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <vector>

namespace fem::bc {

/**
 * @brief Evaluates the effective radiation coefficient.
 *
 * The stored emissivity must lie in [0, 1], the ambient temperature must be a
 * non-negative absolute temperature and the Stefan-Boltzmann constant must be
 * positive. The caller's multiplier scales epsilon sigma and must be
 * non-negative.
 *
 * @param scale Externally computed multiplier, e.g. an amplitude value.
 * @return Validated effective coefficient c = scale * epsilon * sigma.
 */
Precision Radiation::coefficient(Precision scale) const {
    // Effective coefficient including the caller's multiplier
    const Precision c = scale * emissivity_ * stefan_boltzmann_;

    // Validate the stored physical parameters and the effective coefficient
    logging::error(std::isfinite(emissivity_),
        "RADIATION: emissivity must be finite");
    logging::error(emissivity_ >= Precision(0) && emissivity_ <= Precision(1),
        "RADIATION: emissivity must lie in [0,1]");
    logging::error(std::isfinite(ambient_temperature_),
        "RADIATION: ambient temperature must be finite");
    logging::error(ambient_temperature_ >= Precision(0),
        "RADIATION: ambient temperature must be non-negative Kelvin");
    logging::error(std::isfinite(stefan_boltzmann_),
        "RADIATION: Stefan-Boltzmann constant must be finite");
    logging::error(stefan_boltzmann_ > Precision(0),
        "RADIATION: Stefan-Boltzmann constant must be positive");
    logging::error(std::isfinite(scale),
        "RADIATION: amplitude must be finite");
    logging::error(scale >= Precision(0),
        "RADIATION: amplitude must be non-negative");
    logging::error(std::isfinite(c),
        "RADIATION: effective coefficient must be finite");

    return c;
}

/**
 * @brief Assembles the outward radiative heat flow and its tangent.
 *
 * For every surface element the local temperatures T_e are gathered through
 * the active DOF map and interpolated at each quadrature point, T = N^T T_e.
 * The surface integrates
 *
 *     g_i  = integral_Gamma N_i q(T) dGamma,       q(T)  = c (T - T_inf)(T + T_inf)(T^2 + T_inf^2),
 *     J_ij = integral_Gamma N_i N_j q'(T) dGamma,  q'(T) = 4 c T^3,
 *
 * where the factored difference avoids cancellation near equilibrium. On a
 * surface of interpolation order p, q(T) has degree 4p and q'(T) degree 3p,
 * so both integrands have degree 5p and share the same exact quadrature. Trial
 * temperatures below zero are clamped to zero emission, which keeps the
 * Newton globalization well defined, and are reported through physical.
 *
 * @param model_data     Compiled surfaces and reference nodal positions.
 * @param system_dof_ids Scalar node-to-active-temperature equation mapping.
 * @param temperature    Current temperatures in active DOF ordering.
 * @param heat           Outward heat flow in active DOF ordering, accumulated.
 * @param tangent        Sparse triplets receiving dg/dT.
 * @param scale          Multiplier of epsilon sigma.
 * @param physical       Set to false if any quadrature temperature is negative.
 */
void Radiation::assemble(
    const model::ModelData&  model_data,
    const model::SystemDofs& system_dof_ids,
    const DynamicVector&     temperature,
    DynamicVector&           heat,
    TripletList&             tangent,
    Precision                scale,
    bool&                    physical
) const {
    // Validate the surface target, reference geometry and scalar DOF layout
    logging::error(region_ != nullptr,
        "RADIATION: target surface region is not set");
    logging::error(model_data.positions_reference != nullptr,
        "RADIATION: reference positions are not initialized");
    logging::error(system_dof_ids.width() == 1,
        "RADIATION: thermal DOF map must contain exactly one component");
    logging::error(system_dof_ids.nodes() == model_data.positions_reference->rows,
        "RADIATION: thermal DOF map does not match the nodal domain");
    logging::error(temperature.size() == system_dof_ids.size(),
        "RADIATION: temperature does not match the thermal DOF map");
    logging::error(heat.size() == system_dof_ids.size(),
        "RADIATION: heat flow does not match the thermal DOF map");

    // A vanishing coefficient contributes nothing
    const Precision c = coefficient(scale);
    if (c == Precision(0)) return;

    // Trial temperatures below zero are clamped to zero emission
    const Precision ambient = ambient_temperature_;
    const auto      clamp   = [&](Precision t) {
        if (t < Precision(0)) physical = false;
        return std::max(t, Precision(0));
    };

    for (const Index surface_id : region_->data()) {
        // Validate the compiled surface before integrating over it
        logging::error(surface_id >= 0 && surface_id < static_cast<Index>(model_data.surfaces.size()),
            "RADIATION: surface ", surface_id, " is outside the compiled surface domain");

        const auto& surface = model_data.surfaces[surface_id];
        logging::error(surface != nullptr,
            "RADIATION: surface ", surface_id, " is not initialized");

        // Gather the active equations and local temperatures of the surface nodes
        std::vector<Index> rows(surface->n_nodes);
        DynamicVector      local_temperature(surface->n_nodes);
        for (Index i = 0; i < surface->n_nodes; ++i) {
            const Index node = surface->nodes()[i];
            logging::error(node >= 0 && node < system_dof_ids.nodes(),
                "RADIATION: surface references invalid node ", node);

            rows[i] = system_dof_ids(node, 0);
            logging::error(rows[i] >= 0,
                "RADIATION: surface references thermally inactive node ", node);

            local_temperature(i) = temperature(rows[i]);
        }

        // Temperature at a quadrature point, T = N(r, s)^T T_e
        const auto temperature_at = [&](const Vec2& local) {
            return clamp(surface->shape_function(local).dot(local_temperature));
        };

        // Heat flow q(T) and tangent q'(T) as local fields. With T of degree p,
        // N_i q(T) and N_i N_j q'(T) both have degree (k + 1) p, so both
        // integrals use the same quadrature points and J is the exact
        // derivative of the discrete heat flow.
        const auto heat_flow = [&](const Vec2& local, const Vec3&) {
            const Precision t = temperature_at(local);
            return c * (t - ambient) * (t + ambient) * (t * t + ambient * ambient);
        };
        const auto heat_flow_derivative = [&](const Vec2& local, const Vec3&) {
            const Precision t = temperature_at(local);
            return 4 * c * t * t * t;
        };

        // Integrate the local heat flow and tangent over the reference surface
        const Index         p             = surface->interpolation_order();
        const DynamicVector local_heat    = surface->integrate_scalar_shape_vector(
            *model_data.positions_reference, heat_flow, law_degree * p);
        const DynamicMatrix local_tangent = surface->integrate_scalar_shape_matrix(
            *model_data.positions_reference, heat_flow_derivative, (law_degree - 1) * p);

        // Validate the integrated local contribution
        logging::error(local_heat.allFinite(),
            "RADIATION: local heat flow contains NaN or Inf on surface ", surface_id);
        logging::error(local_tangent.allFinite(),
            "RADIATION: local tangent contains NaN or Inf on surface ", surface_id);

        // Scatter the heat flow and append nonzero tangent entries
        for (Index i = 0; i < surface->n_nodes; ++i) {
            heat(rows[i]) += local_heat(i);
            for (Index j = 0; j < surface->n_nodes; ++j) {
                const Precision value = local_tangent(i, j);
                if (value != Precision(0)) tangent.emplace_back(rows[i], rows[j], value);
            }
        }
    }
}

/**
 * @brief Applies radiation as a load at the current target temperature.
 *
 * The external heat input of radiation is the negative outward heat flow,
 *
 *     f_i -= g_i(T),
 *
 * and its load tangent is correspondingly -J. Constraint equations and the
 * system matrix remain unchanged.
 *
 * @param model_data     Compiled surfaces, geometry and target temperature.
 * @param load           Scalar nodal load modified in place.
 * @param load_tangent   Optional triplets receiving -J.
 * @param system_dof_ids Active temperature DOF numbering.
 * @param scale          Multiplier of epsilon sigma.
 */
void Radiation::apply(
    model::ModelData&        model_data,
    model::Field&            load,
    TripletList*             load_tangent,
    constraint::Equations&,
    const model::SystemDofs& system_dof_ids,
    TripletList&,
    Precision                scale
) {
    // Validate the scalar thermal state and load layout
    logging::error(model_data.temperature_target != nullptr,
        "RADIATION: target temperature is not initialized");
    logging::error(load.domain == model::FieldDomain::NODE,
        "RADIATION: target field must be a NODE field");
    logging::error(load.components == 1,
        "RADIATION: target field must have exactly one component");
    logging::error(load.rows == system_dof_ids.nodes(),
        "RADIATION: target field does not match the thermal DOF map");

    // Outward heat flow and tangent at the current target temperature
    DynamicVector heat     = DynamicVector::Zero(system_dof_ids.size());
    TripletList   tangent;
    bool          physical = true;
    assemble(model_data,
             system_dof_ids,
             system_dof_ids.reduce(*model_data.temperature_target),
             heat,
             tangent,
             scale,
             physical);
    logging::error(physical,
        "RADIATION: temperature must be non-negative Kelvin");

    // The external heat input is minus the outward heat flow
    for (Index node = 0; node < system_dof_ids.nodes(); ++node) {
        const Index row = system_dof_ids(node, 0);
        if (row >= 0) load(node, 0) -= heat(row);
    }

    // The load tangent is correspondingly -J
    if (load_tangent == nullptr) return;
    for (const auto& entry : tangent) {
        load_tangent->emplace_back(entry.row(), entry.col(), -entry.value());
    }
}

/**
 * @brief Builds the diagnostic representation of the radiation condition.
 *
 * @return Human-readable target region, emissivity, ambient temperature,
 *         Stefan-Boltzmann constant and optional amplitude.
 */
std::string Radiation::str() const {
    std::ostringstream os;

    // Report the nominal radiation parameters, before amplitude scaling
    os << "RADIATION: target=SFSET "
       << (region_ ? region_->name : std::string("?")) << " ("
       << (region_ ? region_->size() : 0) << ")"
       << ", emissivity=" << emissivity_
       << ", ambient="    << ambient_temperature_
       << ", sigma="      << stefan_boltzmann_;

    // Optional amplitude reference
    if (amplitude_) os << ", amplitude=" << amplitude_->name;

    return os.str();
}

/**
 * @brief Checks whether another definition replaces this radiation condition on OP=MOD.
 *
 * A replacement must be a radiation condition on the same surface region.
 * Emissivity, sink temperature and amplitude are replacement values.
 *
 * @param other      Incoming definition of the same condition family.
 * @param identified True if an original input identifier selected this definition (unused).
 * @return True if other occupies the same condition-history target.
 */
bool Radiation::same_target(const Condition& other, bool) const {
    // Only another radiation on the same surface replaces this one
    const auto* radiation = dynamic_cast<const Radiation*>(&other);
    return radiation && same_region(region_, radiation->region_);
}

} // namespace fem::bc
