/**
 * @file convection.cpp
 * @brief Implements linear thermal convection RHS and boundary-operator assembly.
 *
 * Newton cooling separates naturally into a prescribed ambient source
 *
 *     q_h = integral_Gamma h T_inf N^T dGamma
 *
 * and an unknown-dependent symmetric boundary operator
 *
 *     K_h = integral_Gamma h N N^T dGamma.
 *
 * Both terms are integrated in the reference configuration. Shape-product
 * integration uses a dedicated higher-order surface quadrature because
 * `N_i N_j` has higher polynomial order than ordinary surface loading.
 *
 * @see Convection
 * @see model::SurfaceInterface::integrate_scalar_shape_matrix
 *
 * @author Finn Eggers
 * @date 18.09.2026
 */

#include "convection.h"

#include "../../core/config.h"
#include "../../core/logging.h"
#include "../../model/model_data.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <exception>
#include <sstream>
#include <vector>

#ifdef _OPENMP
    #include <omp.h>
#endif

namespace fem::bc {

/**
 * Evaluates the effective film coefficient used by both convection contributions.
 *
 * The stored film coefficient h must be finite and non-negative. The caller's
 * multiplier is applied to h and checked before assembling the boundary operator.
 *
 * @param scale Externally computed multiplier.
 * @return Validated effective film coefficient.
 */
Precision Convection::effective_film_coefficient(Precision scale) const {
    // Effective film coefficient including the caller's multiplier
    const Precision h = film_coefficient_ * scale;

    // Validate the stored physical parameters and the effective coefficient
    logging::error(std::isfinite(film_coefficient_),
        "CONVECTION: film coefficient must be finite");
    logging::error(film_coefficient_ >= Precision(0),
        "CONVECTION: film coefficient must be non-negative");
    logging::error(std::isfinite(ambient_temperature_),
        "CONVECTION: ambient temperature must be finite");
    logging::error(std::isfinite(h),
        "CONVECTION: effective film coefficient must be finite");
    logging::error(h >= Precision(0),
        "CONVECTION: effective film coefficient must be non-negative");

    return h;
}

/**
 * Assembles the complete Newton cooling contribution to the thermal system.
 *
 * The outward surface flux is q_n = h * (T - T_inf). Its weak form separates
 * into a prescribed ambient source and a temperature-dependent operator:
 *
 *     q_h = integral_Gamma h T_inf N^T dGamma
 *     K_h = integral_Gamma h N N^T dGamma.
 *
 * apply_rhs() accumulates q_h into the scalar nodal RHS. apply_matrix()
 * maps K_h through the active temperature DOF indices and appends sparse
 * triplets. Both surface integrals use the reference configuration.
 *
 * The caller supplies a common scale for h, its ambient source and boundary
 * operator. Equations remain unchanged.
 *
 * @param model_data     Compiled surfaces and reference nodal positions.
 * @param load           Scalar thermal load modified in place.
 * @param system_dof_ids Active temperature DOF numbering used for K_h.
 * @param system_matrix  Sparse system-matrix triplets receiving K_h.
 * @param scale          Common multiplier of h and the ambient source.
 */
void Convection::apply(
    model::ModelData&        model_data,
    model::Field&            load,
    TripletList*,
    constraint::Equations&,
    const model::SystemDofs& system_dof_ids,
    TripletList&             system_matrix,
    Precision                scale
) {
    // Assemble the ambient source q_h and boundary operator K_h separately
    apply_rhs(model_data, load, scale);
    apply_matrix(model_data, system_dof_ids, system_matrix, scale);
}

/**
 * Assembles the prescribed ambient source into the scalar thermal RHS.
 *
 * The unknown-independent ambient term is
 *
 *     q_i += sum_k N_i(x_k) * h * T_inf * J_s(x_k) * w_k.
 *
 * Each surface performs the shape-function and physical reference-area
 * integration. Its local heat-flow vector is scattered into the scalar nodal
 * RHS. OpenMP updates are atomic because neighboring surfaces may share nodes.
 *
 * @param model_data Compiled surface topology and reference geometry.
 * @param rhs        Scalar nodal thermal RHS receiving the ambient source.
 */
void Convection::apply_rhs(
    model::ModelData& model_data,
    model::Field&     rhs,
    Precision         scale
) {
    // Validate the surface target, reference geometry and scalar RHS domain
    logging::error(region_ != nullptr,
        "CONVECTION: target surface region is not set");
    logging::error(model_data.positions_reference != nullptr,
        "CONVECTION: reference positions are not initialized");
    logging::error(rhs.domain == model::FieldDomain::NODE,
        "CONVECTION: target field must be a NODE field");
    logging::error(rhs.components == 1,
        "CONVECTION: target field must have exactly one component");

    // The film coefficient is shared by the ambient source and operator; a
    // vanishing coefficient contributes nothing.
    const Precision h = effective_film_coefficient(scale);
    if (h == Precision(0)) return;

    // Ambient source, surface targets and raw RHS storage for the parallel scatter
    const Precision source        = h * ambient_temperature_;
    const auto&     surface_ids   = region_->data();
    const Index     surface_count = static_cast<Index>(surface_ids.size());
    const Index     node_count    = rhs.rows;
    Precision*      rhs_data      = rhs.data();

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
    // Each surface contributes integral(N^T * h * T_inf dGamma).
    // Atomic additions preserve contributions at nodes shared by surfaces.
    for (Index surface_index = 0; surface_index < surface_count; ++surface_index) {
        // Skip the remaining work once a worker has failed
        if (failed.load(std::memory_order_relaxed)) {
            continue;
        }

        try {
            // Validate the compiled surface before integrating over it
            const Index surface_id = surface_ids[surface_index];
            logging::error(surface_id >= 0 && surface_id < static_cast<Index>(model_data.surfaces.size()),
                "CONVECTION: surface ", surface_id, " is outside the compiled surface domain");

            const auto& surface = model_data.surfaces[surface_id];
            logging::error(surface != nullptr,
                "CONVECTION: surface ", surface_id, " is not initialized");

            // Integrate the local nodal contribution over the reference surface
            const DynamicVector local = surface->integrate_scalar_shape_vector(
                *model_data.positions_reference,
                [source](const Vec3&) -> Precision { return source; }
            );

            // Validate the integrated local contribution
            logging::error(local.size() == surface->n_nodes,
                "CONVECTION: local ambient source does not match the connectivity of surface ", surface_id);
            logging::error(local.allFinite(),
                "CONVECTION: local ambient source contains NaN or Inf on surface ", surface_id);

            // Scatter atomically because neighboring surfaces may share nodes
            for (Index local_node = 0; local_node < surface->n_nodes; ++local_node) {
                const Index node_id = surface->nodes()[local_node];
                logging::error(node_id >= 0 && node_id < node_count,
                    "CONVECTION: surface references node ", node_id, " outside the thermal RHS domain");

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
 * Assembles the temperature-dependent convection boundary operator.
 *
 * For every surface element, the local matrix is integrated consistently:
 *
 *     (K_h^e)_ij = integral_Gamma_e h * N_i(x) * N_j(x) dGamma
 *
 *     (K_h^e)_ij = sum_k h * N_i(x_k) * N_j(x_k) * J_s(x_k) * w_k.
 *
 * The surface implementation computes the reference-area Jacobian, the
 * shape-function products and their quadrature. Each local node is mapped
 * through system_dof_ids to its active thermal equation index. Nonzero entries
 * are appended as sparse triplets; duplicate global entries are combined
 * subsequently during sparse matrix construction.
 *
 * @param model_data     Compiled surface topology and reference geometry.
 * @param system_dof_ids Scalar node-to-active-temperature equation mapping.
 * @param matrix         Sparse triplet list receiving convection operator entries.
 */
void Convection::apply_matrix(
    model::ModelData&        model_data,
    const model::SystemDofs& system_dof_ids,
    TripletList&             matrix,
    Precision                scale
) {
    // Validate the surface geometry and scalar thermal equation numbering
    logging::error(region_ != nullptr,
        "CONVECTION: target surface region is not set");
    logging::error(model_data.positions_reference != nullptr,
        "CONVECTION: reference positions are not initialized");
    logging::error(system_dof_ids.nodes() == model_data.positions_reference->rows,
        "CONVECTION: thermal DOF map does not match the nodal domain");
    logging::error(system_dof_ids.width() == 1,
        "CONVECTION: thermal DOF map must contain exactly one component");

    // The film coefficient is shared by the ambient source and operator
    const Precision h = effective_film_coefficient(scale);
    if (h == Precision(0)) return;

    // Reference geometry and surface targets
    const auto& positions     = *model_data.positions_reference;
    const auto& surface_ids   = region_->data();
    const Index surface_count = static_cast<Index>(surface_ids.size());

    // Limit the number of workers to the available surfaces
#ifdef _OPENMP
    const Index worker_count = std::max<Index>(
        1,
        std::min(global_config.max_threads, std::max<Index>(surface_count, 1))
    );
#else
    const Index worker_count = 1;
#endif

    // Each OpenMP worker owns a sparse triplet buffer, avoiding synchronized
    // matrix insertion. Shared-node contributions produce duplicate entries,
    // which are subsequently summed during global sparse assembly.
    std::vector<TripletList> thread_triplets(worker_count);

    // First exception raised by any worker, rethrown after the parallel loop
    std::atomic_bool   failed{false};
    std::exception_ptr failure = nullptr;

#ifdef _OPENMP
    #pragma omp parallel for schedule(static, 128) num_threads(worker_count) if(worker_count > 1)
#endif
    for (Index surface_index = 0; surface_index < surface_count; ++surface_index) {
        // Skip the remaining work once a worker has failed
        if (failed.load(std::memory_order_relaxed)) {
            continue;
        }

        try {
            // Triplet buffer of the executing worker
#ifdef _OPENMP
            const int worker = omp_get_thread_num();
#else
            const Index worker = 0;
#endif
            auto& local_triplets = thread_triplets[static_cast<Index>(worker)];

            // Validate the compiled surface before integrating over it
            const Index surface_id = surface_ids[surface_index];
            logging::error(surface_id >= 0 && surface_id < static_cast<Index>(model_data.surfaces.size()),
                "CONVECTION: surface ", surface_id, " is outside the compiled surface domain");

            const auto& surface = model_data.surfaces[surface_id];
            logging::error(surface != nullptr,
                "CONVECTION: surface ", surface_id, " is not initialized");

            // Integrate the local boundary operator over the reference surface
            const DynamicMatrix local = surface->integrate_scalar_shape_matrix(
                positions,
                [h](const Vec3&) -> Precision { return h; }
            );

            // Validate the integrated local contribution
            logging::error(local.rows() == surface->n_nodes && local.cols() == surface->n_nodes,
                "CONVECTION: local boundary matrix does not match surface connectivity");
            logging::error(local.allFinite(),
                "CONVECTION: local boundary matrix contains NaN or Inf");

            // Map local node pairs to active thermal equations and append nonzero entries
            for (Index i = 0; i < surface->n_nodes; ++i) {
                const Index node_i = surface->nodes()[i];
                logging::error(node_i >= 0 && node_i < system_dof_ids.nodes(),
                    "CONVECTION: surface references invalid node ", node_i);

                const Index row = system_dof_ids(node_i, 0);
                logging::error(row >= 0,
                    "CONVECTION: surface references thermally inactive node ", node_i);

                for (Index j = 0; j < surface->n_nodes; ++j) {
                    const Index node_j = surface->nodes()[j];
                    logging::error(node_j >= 0 && node_j < system_dof_ids.nodes(),
                        "CONVECTION: surface references invalid node ", node_j);

                    const Index col = system_dof_ids(node_j, 0);
                    logging::error(col >= 0,
                        "CONVECTION: surface references thermally inactive node ", node_j);

                    const Precision value = local(i, j);
                    if (value != Precision(0)) {
                        local_triplets.emplace_back(row, col, value);
                    }
                }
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

    // Merge thread-local triplets; duplicate global (row, column) entries are
    // intentionally retained for the subsequent sparse matrix construction.
    Index additional = 0;
    for (const auto& local : thread_triplets) {
        additional += static_cast<Index>(local.size());
    }
    matrix.reserve(matrix.size() + additional);

    for (const auto& local : thread_triplets) {
        matrix.insert(matrix.end(), local.begin(), local.end());
    }
}


/**
 * Builds the diagnostic representation of the convection condition.
 *
 * @return Human-readable target region, nominal film coefficient, ambient
 *         temperature and optional amplitude.
 */
std::string Convection::str() const {
    std::ostringstream os;

    // Report the nominal convection parameters, before amplitude scaling
    os << "CONVECTION: target=SFSET "
       << (region_ ? region_->name : std::string("?")) << " ("
       << (region_ ? region_->size() : 0) << ")"
       << ", h=" << film_coefficient_
       << ", ambient=" << ambient_temperature_;

    // Optional amplitude reference
    if (amplitude_) os << ", amplitude=" << amplitude_->name;

    return os.str();
}

/**
 * @brief Checks whether another definition replaces this convection condition on OP=MOD.
 *
 * A replacement must be a convection condition on the same surface region.
 * Film coefficient, sink temperature and amplitude are replacement values.
 *
 * @param other      Incoming definition of the same condition family.
 * @param identified True if an original input identifier selected this definition (unused).
 * @return True if other occupies the same condition-history target.
 */
bool Convection::same_target(const Condition& other, bool) const {
    // Only another convection on the same surface replaces this one
    const auto* convection = dynamic_cast<const Convection*>(&other);
    return convection && same_region(region_, convection->region_);
}

} // namespace fem::bc
