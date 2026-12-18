/**
 * @file concentrated_heat_flux.cpp
 * @brief Assembles prescribed nodal power into the thermal balance.
 *
 * Concentrated heat flow acts directly on temperature DOFs and requires no
 * surface or volume Jacobian. The thermal analysis supplies amplitude scaling;
 * this implementation validates active targets and accumulates their power.
 */

#include "concentrated_heat_flux.h"

#include "../../core/logging.h"
#include "../../data/field.h"

#include <cmath>
#include <sstream>

namespace fem::bc {

/**
 * Adds scaled power to every selected node in the scalar thermal RHS.
 *
 * Positive power supplies heat, negative power removes it. Nodes without a
 * thermal equation are rejected so prescribed power cannot be silently lost.
 * Constraint equations and sparse matrix contributions remain unchanged.
 *
 * @param load           Nodal scalar heat-flow field modified in place.
 * @param system_dof_ids Scalar thermal numbering used to validate targets.
 * @param scale          Amplitude or step multiplier evaluated by the analysis.
 */
void ConcentratedHeatFlux::apply(
    model::ModelData&,
    model::Field&            load,
    TripletList*,
    constraint::Equations&,
    const model::SystemDofs& system_dof_ids,
    TripletList&,
    Precision                scale
) {
    // Effective nodal power including the caller's multiplier
    const Precision power = scale * power_;

    // Validate the target, the thermal field and the effective power
    logging::error(region_ != nullptr,
        "CFLUX: target node region is not set");
    logging::error(load.domain == model::FieldDomain::NODE,
        "CFLUX: target field must be a NODE field");
    logging::error(load.components == 1,
        "CFLUX: target field must have exactly one component");
    logging::error(system_dof_ids.nodes() == load.rows,
        "CFLUX: thermal DOF numbering does not match the nodal domain");
    logging::error(system_dof_ids.width() == 1,
        "CFLUX: thermal DOF numbering must contain exactly one component");
    logging::error(std::isfinite(power_),
        "CFLUX: prescribed power must be finite");
    logging::error(std::isfinite(power),
        "CFLUX: scaled power must be finite");

    // Concentrated power is already a nodal load and needs no geometric measure
    for (const Index node : region_->data()) {
        // Validate the node before indexing the load and the DOF numbering
        logging::error(node >= 0 && node < load.rows,
            "CFLUX: node is outside the thermal RHS domain: ", node);
        logging::error(system_dof_ids(node, 0) >= 0,
            "CFLUX: node has no active temperature DOF: ", node);

        load(node, 0) += power;
    }
}

/**
 * @brief Builds a compact diagnostic representation of the concentrated heat flux.
 *
 * The output reports the semantic node target and the nominal power before
 * temporal scaling.
 *
 * @return Human-readable concentrated-heat-flux description.
 */
std::string ConcentratedHeatFlux::str() const {
    std::ostringstream os;

    // Report the stored power before temporal scaling
    os << "CFLUX: target=" << (region_ ? region_->name : "?") << ", power=" << power_;
    return os.str();
}

/**
 * @brief Checks whether another definition replaces this concentrated heat flux on OP=MOD.
 *
 * A replacement must be a concentrated heat flux on the same node region.
 * Magnitude and amplitude are replacement values.
 *
 * @param other      Incoming definition of the same condition family.
 * @param identified True if an original input identifier selected this definition (unused).
 * @return True if other occupies the same condition-history target.
 */
bool ConcentratedHeatFlux::same_target(const Condition& other, bool) const {
    // Only another concentrated heat flux on the same nodes replaces this one
    const auto* flux = dynamic_cast<const ConcentratedHeatFlux*>(&other);
    return flux && same_region(region_, flux->region_);
}

} // namespace fem::bc
