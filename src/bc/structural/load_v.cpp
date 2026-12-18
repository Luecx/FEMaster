/**
 * @file load_v.cpp
 * @brief Implements consistent integration of distributed body-force densities.
 *
 * `VLoad` converts a prescribed force density to equivalent nodal forces through
 * the element weak-form contribution
 *
 *     f_e = integral_Omega_e N^T b dOmega.
 *
 * The structural element owns interpolation, quadrature and the reference
 * volume Jacobian. This implementation supplies the vector field `b(x)`,
 * including caller-provided scaling and local-to-global transformation. Body
 * forces are dead loads in the reference configuration.
 *
 * The stored vector already has units of force per volume. Consequently the
 * element integration is called with density scaling disabled; multiplying by
 * material density here would incorrectly turn the load into a mass-dependent
 * inertia term.
 *
 * @see VLoad
 * @see Condition
 * @see model::StructuralElement
 *
 * @author Finn Eggers
 * @date 17.09.2026
 */

#include "load_v.h"

#include "../../core/logging.h"
#include "../../model/element/element_structural.h"
#include "../../model/model_data.h"

#include <cmath>
#include <sstream>

namespace fem::bc {

/**
 * Integrates the prescribed body-force density over all selected elements.
 *
 * The calling analysis scales the nominal body-force density.
 * Omitted NaN components contribute zero.
 *
 * Each structural element assembles the consistent contribution
 *
 *     f_e = integral_Omega N^T(x) * b(x) dOmega.
 *
 * The integrator evaluates the shape functions, quadrature and physical
 * volume Jacobian. This method provides the global force-density vector
 * b(x), optionally transforming a local vector by the spatially varying
 * coordinate-system basis A(x). Density scaling is disabled because b already
 * represents force per unit volume, rather than acceleration.
 *
 * The elements integrate over their reference volume, so a body force is
 * always a dead load. The reader does not offer a follower option for this
 * load type; a follower definition is therefore an internal error.
 *
 * @param model_data Compiled structural elements and nodal geometry.
 * @param load       Global nodal force field modified in place.
 * @param scale      Multiplier of the nominal body-force density.
 */
void VLoad::apply(
    model::ModelData&      model_data,
    model::Field&          load,
    TripletList*,
    constraint::Equations&,
    const model::SystemDofs&,
    TripletList&,
    Precision              scale
) {
    // Validate the definition; body forces are always dead loads
    logging::error(model_data.positions_reference != nullptr,
        "VLOAD: reference positions field is not initialized");
    logging::error(region_ != nullptr,
        "VLOAD: target element region is not initialized");
    logging::error(!follower_,
        "VLOAD: follower body forces are not supported");

    // Density-independent body-force components are prescribed in local axes
    Vec3 body_force = Vec3::Zero();
    for (Index i = 0; i < 3; ++i) {
        if (std::isfinite(values_[i])) body_force[i] = scale * values_[i];
    }

    // A vanishing scaled body force contributes no load
    if (body_force.isZero()) return;

    // Convert the distributed body force into equivalent nodal forces:
    //
    //     f_i += sum_q N_i(x_q) * b(x_q) * det(J(x_q)) * w_q
    //
    // The structural integrator evaluates the shape functions N_i and the
    // geometric quadrature measure det(J) * w_q. Density scaling is disabled
    // because body_force already has units of force per unit volume.
    //
    // For an assigned orientation, the callback supplies
    //
    //     b_global(x_q) = A(x_q) * b_local,
    //
    // evaluating the local-to-global axes separately at every quadrature point.
    for (Index element_id : *region_) {
        // Only compiled structural elements carry a volume to integrate over
        const auto& element = model_data.elements[element_id];
        if (!element) continue;

        auto* structural = element->as<model::StructuralElement>();
        if (!structural) continue;

        // Integrate the global body-force density over the reference volume
        structural->integrate_vector_field(
            load,
            false,
            [&](const Vec3& position) -> Vec3 {
                if (!orientation_) return body_force;

                const auto axes = orientation_->basis(position);
                return axes * body_force;
            }
        );
    }
}

/**
 * Builds a compact diagnostic representation of the body-force density.
 *
 * The output reports the semantic element target, nominal vector and optional
 * orientation and amplitude. The values are shown before coordinate
 * transformation and temporal scaling.
 *
 * @return Human-readable volume-load description.
 */
std::string VLoad::str() const {
    std::ostringstream os;

    // Report the stored force density without scaling or transformation
    os << "VLOAD: target=ELSET "
       << (region_ ? region_->name : std::string("?")) << " ("
       << (region_ ? region_->size() : 0) << "), values=["
       << values_[0] << ", " << values_[1] << ", " << values_[2] << "]";

    // Optional orientation and amplitude references
    if (orientation_) os << ", orientation=" << orientation_->name;
    if (amplitude_  ) os << ", amplitude="   << amplitude_  ->name;

    return os.str();
}

/**
 * @brief Checks whether another definition replaces this volume load on OP=MOD.
 *
 * A replacement must be a volume load on the same element region with the
 * same component mask. Magnitudes and amplitude are replacement values.
 *
 * @param other      Incoming definition of the same condition family.
 * @param identified True if an original input identifier selected this definition (unused).
 * @return True if other occupies the same condition-history target.
 */
bool VLoad::same_target(const Condition& other, bool) const {
    // Only another volume load on the same elements and mask replaces this one
    const auto* load = dynamic_cast<const VLoad*>(&other);
    return load && same_region(region_, load->region_)
                && same_mask  (values_, load->values_);
}

} // namespace fem::bc
