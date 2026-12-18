/**
 * @file heat_flux.cpp
 * @brief Implements consistent prescribed thermal surface-flux assembly.
 *
 * The prescribed scalar heat flux is integrated in the reference configuration.
 * At every quadrature point the surface shape functions distribute the physical
 * heat-flow density to the connected nodes, producing
 *
 *     q_e = integral_Gamma_e N^T q_bar dGamma.
 *
 * The assembly supplies a uniform load multiplier before integration.
 *
 * @see HeatFlux
 * @see model::SurfaceInterface
 *
 * @author Finn Eggers
 * @date 18.09.2026
 */

#include "heat_flux.h"

#include "../../core/config.h"
#include "../../core/logging.h"
#include "../../model/model_data.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <exception>
#include <sstream>

namespace fem::bc {

/**
 * Integrates the prescribed scalar surface heat flux into the thermal RHS.
 *
 * The calling analysis scales the nominal heat flux before integration.
 *
 * For each selected surface Gamma_e, the consistent nodal heat-flow vector is
 *
 *     q_e = integral_Gamma_e N^T(x) * q dGamma
 *
 * and the quadrature implementation evaluates, for every surface node i,
 *
 *     q_i += sum_k N_i(x_k) * q * J_s(x_k) * w_k.
 *
 * The surface integration routine computes the shape functions N_i, physical
 * reference-area Jacobian J_s and quadrature weights w_k. This method scatters
 * the resulting local scalar contributions into the global nodal RHS. Adjacent
 * surfaces may share nodes, so OpenMP scattering uses atomic accumulation.
 *
 * @param model_data Compiled surfaces and reference nodal positions.
 * @param load       Scalar nodal thermal load modified in place.
 * @param scale      Amplitude or step multiplier evaluated by the analysis.
 */
void HeatFlux::apply(
    model::ModelData&      model_data,
    model::Field&          load,
    TripletList*,
    constraint::Equations&,
    const model::SystemDofs&,
    TripletList&,
    Precision              scale
) {
    // Effective heat flux including the caller's multiplier
    const Precision flux = scale * heat_flux_;

    // Validate the target, the reference geometry, the scalar field and the flux
    logging::error(region_ != nullptr,
        "HEATFLUX: target surface region is not set");
    logging::error(model_data.positions_reference != nullptr,
        "HEATFLUX: reference positions are not initialized");
    logging::error(load.domain == model::FieldDomain::NODE,
        "HEATFLUX: target field must be a NODE field");
    logging::error(load.components == 1,
        "HEATFLUX: target field must have exactly one component");
    logging::error(std::isfinite(heat_flux_),
        "HEATFLUX: prescribed heat flux must be finite");
    logging::error(std::isfinite(flux),
        "HEATFLUX: effective heat flux must be finite");

    // A vanishing flux contributes no load
    if (flux == Precision(0)) return;

    // Integrate each surface independently; accumulate shared nodal RHS entries
    // atomically when the surface traversal runs in parallel.
    const auto& surface_ids   = region_->data();
    const Index surface_count = static_cast<Index>(surface_ids.size());
    const Index node_count    = load.rows;
    Precision*  rhs_data      = load.data();

    // Limit the number of workers to the available surfaces
#ifdef _OPENMP
    const Index worker_count = std::max<Index>(
        1,
        std::min(global_config.max_threads, std::max<Index>(surface_count, 1))
    );
#else
    const Index worker_count = 1;
#endif

    // First exception raised by any worker, rethrown after the parallel loop
    std::atomic_bool   failed{false};
    std::exception_ptr failure = nullptr;

#ifdef _OPENMP
    #pragma omp parallel for schedule(static, 256) num_threads(worker_count) if(worker_count > 1)
#endif
    // Each worker integrates a local surface vector; atomic additions preserve
    // contributions from adjacent surfaces sharing the same thermal node.
    for (Index surface_index = 0; surface_index < surface_count; ++surface_index) {
        // Skip the remaining work once a worker has failed
        if (failed.load(std::memory_order_relaxed)) {
            continue;
        }

        try {
            // Validate the compiled surface before integrating over it
            const Index surface_id = surface_ids[surface_index];
            logging::error(surface_id >= 0 && surface_id < static_cast<Index>(model_data.surfaces.size()),
                "HEATFLUX: surface ", surface_id, " is outside the compiled surface domain");

            const auto& surface = model_data.surfaces[surface_id];
            logging::error(surface != nullptr,
                "HEATFLUX: surface ", surface_id, " is not initialized");

            // Integrate the local nodal contribution over the reference surface
            const DynamicVector local = surface->integrate_scalar_shape_vector(
                *model_data.positions_reference,
                [flux](const Vec3&) -> Precision { return flux; }
            );

            // Validate the integrated local contribution
            logging::error(local.size() == surface->n_nodes,
                "HEATFLUX: local surface load does not match the connectivity of surface ", surface_id);
            logging::error(local.allFinite(),
                "HEATFLUX: local surface load contains NaN or Inf on surface ", surface_id);

            // Scatter atomically because neighboring surfaces may share nodes
            for (Index local_node = 0; local_node < surface->n_nodes; ++local_node) {
                const Index node_id = surface->nodes()[local_node];
                logging::error(node_id >= 0 && node_id < node_count,
                    "HEATFLUX: surface references node ", node_id, " outside the thermal RHS domain");

                const Precision contribution = local(local_node);
#ifdef _OPENMP
                #pragma omp atomic update
#endif
                rhs_data[node_id] += contribution;
            }
        } catch (...) {
            // Record the first failure; later failures are dropped
            failed.store(true, std::memory_order_relaxed);
#ifdef _OPENMP
            #pragma omp critical
#endif
            {
                if (!failure) {
                    failure = std::current_exception();
                }
            }
        }
    }

    // Propagate the first worker failure to the caller
    if (failure) {
        std::rethrow_exception(failure);
    }
}


/**
 * Builds the diagnostic representation of the prescribed surface heat flux.
 *
 * @return Human-readable target region, nominal value and optional amplitude.
 */
std::string HeatFlux::str() const {
    std::ostringstream os;

    // Report the stored flux before temporal scaling or surface integration
    os << "HEATFLUX: target=SFSET "
       << (region_ ? region_->name : std::string("?")) << " ("
       << (region_ ? region_->size() : 0) << "), value=" << heat_flux_;

    // Optional amplitude reference
    if (amplitude_) os << ", amplitude=" << amplitude_->name;

    return os.str();
}

/**
 * @brief Checks whether another definition replaces this surface heat flux on OP=MOD.
 *
 * A replacement must be a surface heat flux on the same surface region.
 * Magnitude and amplitude are replacement values.
 *
 * @param other      Incoming definition of the same condition family.
 * @param identified True if an original input identifier selected this definition (unused).
 * @return True if other occupies the same condition-history target.
 */
bool HeatFlux::same_target(const Condition& other, bool) const {
    // Only another heat flux on the same surface replaces this one
    const auto* flux = dynamic_cast<const HeatFlux*>(&other);
    return flux && same_region(region_, flux->region_);
}

} // namespace fem::bc
