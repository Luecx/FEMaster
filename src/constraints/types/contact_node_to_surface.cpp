/**
 * @file contact_node_to_surface.cpp
 * @brief Implements frictionless node-to-surface penalty contact.
 *
 * For a slave node x_s and its closest point x_m(xi) on a master facet, the
 * closest-point condition (x_s - x_m) . a_alpha = 0 defines the motion of xi.
 * Linearizing it gives
 *
 *     A dxi = b du,   A_ab = a_a . a_b - (x_s - x_m) . a_ab,
 *
 * which is solved on the subspace in which the closest point may move: the
 * whole facet for interior points, the edge direction for edge points and no
 * motion at corners. The tangent follows from the derivatives of the gap, the
 * master shape weights and the master normal along that closest-point motion.
 *
 * @see contact_node_to_surface.h
 *
 * @author Finn Eggers
 * @date 03.12.2026
 */

#include "contact_node_to_surface.h"

#include "../../core/logging.h"
#include "../../model/geometry/surface/surface.h"
#include "../../model/model_data.h"

#include <Eigen/Cholesky>

#include <algorithm>
#include <cmath>
#include <type_traits>
#include <utility>
#include <vector>

namespace fem::constraint {

NodeToSurfaceContact::NodeToSurfaceContact(model::SurfaceRegion::Ptr master,
                                           model::NodeRegion::Ptr    slave,
                                           Precision                 max_distance,
                                           Precision                 penalty_stiffness,
                                           Precision                 contact_clearance,
                                           bool                      flip_master_normal)
    : Contact(std::move(master), max_distance, penalty_stiffness, contact_clearance, flip_master_normal),
      slave_nodes(std::move(slave)) {
    logging::error(slave_nodes != nullptr && slave_nodes->size() > 0,
        "CONTACT: slave node region is empty or undefined");
}

template<Index N>
void NodeToSurfaceContact::assemble_pair(const model::Surface<N>& surface,
                                         Index                    slave_node,
                                         const Vec2&              local,
                                         const model::Field&      node_coords,
                                         model::SystemDofs&       system_nodal_dofs,
                                         model::NodeData&         nodal_forces,
                                         TripletList&             triplets) const {
    // Local DOFs: slave node followed by the N master nodes
    constexpr Index n_dofs = 3 * (N + 1);

    using LocalMap    = StaticMatrix<3, n_dofs>;
    using LocalRow    = StaticMatrix<1, n_dofs>;
    using LocalVector = StaticMatrix<n_dofs, 1>;
    using LocalMatrix = StaticMatrix<n_dofs, n_dofs>;
    using LocalMotion = StaticMatrix<2, n_dofs>;

    // Natural-coordinate derivative bound; larger values of tiny or
    // edge-aligned facets overpredict sliding and fall back to fixed xi
    constexpr Precision maximum_local_derivative = Precision(5000);
    constexpr Precision edge_tolerance           = Precision(1e-7);

    const Precision r = local(0);
    const Precision s = local(1);

    const StaticMatrix<N, 1> shape   = surface.shape_function         (r, s);
    const StaticMatrix<N, 2> dshape  = surface.shape_derivative       (r, s);
    const StaticMatrix<N, 3> d2shape = surface.shape_second_derivative(r, s);
    const StaticMatrix<N, 3> coords  = surface.node_coords_global(node_coords);

    // Covariant tangents a_r, a_s and their derivatives a_rr, a_ss, a_rs
    const StaticMatrix<3, 2> tangents   = coords.transpose() * dshape;
    const StaticMatrix<3, 3> curvatures = coords.transpose() * d2shape;

    const Vec3 a_r  = tangents  .col(0);
    const Vec3 a_s  = tangents  .col(1);
    const Vec3 a_rr = curvatures.col(0);
    const Vec3 a_ss = curvatures.col(1);
    const Vec3 a_rs = curvatures.col(2);

    const Vec3      cross    = a_r.cross(a_s);
    const Precision jacobian = cross.norm();
    logging::error(std::isfinite(jacobian) && jacobian > Precision(1e-14),
        "CONTACT: singular master surface jacobian");

    const Precision sign   = flip_normal ? Precision(-1) : Precision(1);
    const Vec3      normal = sign * cross / jacobian;
    const Vec3      offset = node_coords.row_vec3(slave_node) - coords.transpose() * shape;
    const Precision gap    = offset.dot(normal) - clearance;

    if (gap > closed_gap_tolerance) return;

    // Derivatives of offset and tangents at fixed natural coordinates
    LocalMap d_offset    = LocalMap::Zero();
    LocalMap d_tangent_r = LocalMap::Zero();
    LocalMap d_tangent_s = LocalMap::Zero();

    d_offset.template block<3, 3>(0, 0) = Mat3::Identity();
    for (Index k = 0; k < N; ++k) {
        d_offset   .template block<3, 3>(0, 3 * (k + 1)) = -shape (k)    * Mat3::Identity();
        d_tangent_r.template block<3, 3>(0, 3 * (k + 1)) =  dshape(k, 0) * Mat3::Identity();
        d_tangent_s.template block<3, 3>(0, 3 * (k + 1)) =  dshape(k, 1) * Mat3::Identity();
    }

    // Count the facet boundaries the closest point lies on. Inside the facet it
    // moves freely, on one edge only along it and at a corner not at all.
    Index boundaries = 0;
    Vec2  edge       = Vec2::Zero();

    const auto on_boundary = [&](bool hit, const Vec2& direction) {
        if (!hit) return;
        ++boundaries;
        edge = direction;
    };

    if constexpr (N == 3 || N == 6) {
        on_boundary(std::abs(r)                  <= edge_tolerance, Vec2(Precision(0), Precision( 1)));
        on_boundary(std::abs(s)                  <= edge_tolerance, Vec2(Precision(1), Precision( 0)));
        on_boundary(std::abs(Precision(1) - r - s) <= edge_tolerance, Vec2(Precision(1), Precision(-1)));
    } else {
        on_boundary(std::abs(Precision(1) - std::abs(r)) <= edge_tolerance, Vec2(Precision(0), Precision(1)));
        on_boundary(std::abs(Precision(1) - std::abs(s)) <= edge_tolerance, Vec2(Precision(1), Precision(0)));
    }

    LocalMotion d_local = LocalMotion::Zero();

    if (boundaries < 2) {
        StaticMatrix<2, 2> metric;
        metric(0, 0) = a_r.dot(a_r) - offset.dot(a_rr);
        metric(1, 1) = a_s.dot(a_s) - offset.dot(a_ss);
        metric(0, 1) = a_r.dot(a_s) - offset.dot(a_rs);
        metric(1, 0) = metric(0, 1);

        LocalMotion rhs;
        rhs.row(0) = a_r.transpose() * d_offset + offset.transpose() * d_tangent_r;
        rhs.row(1) = a_s.transpose() * d_offset + offset.transpose() * d_tangent_s;

        const DynamicMatrix basis = boundaries == 0 ? DynamicMatrix(StaticMatrix<2, 2>::Identity())
                                                    : DynamicMatrix(edge);

        const Eigen::LDLT<DynamicMatrix> solver(basis.transpose() * metric * basis);
        const Precision                  scale = std::max(metric.norm(), Precision(1e-16));

        if (solver.info() == Eigen::Success && (solver.vectorD().array() > Precision(1e-12) * scale).all()) {
            d_local = basis * solver.solve(basis.transpose() * rhs);
        }

        if (!d_local.allFinite() || d_local.norm() > maximum_local_derivative) {
            d_local.setZero();
        }
    }

    const auto skew = [](const Vec3& v) {
        Mat3 matrix;
        matrix << Precision(0), -v(2),         v(1),
                  v(2),         Precision(0), -v(0),
                 -v(1),         v(0),         Precision(0);
        return matrix;
    };

    // Total derivatives including the closest-point motion
    const LocalMap d_point_offset = d_offset - tangents * d_local;
    const LocalMap d_a_r          = d_tangent_r + a_rr * d_local.row(0) + a_rs * d_local.row(1);
    const LocalMap d_a_s          = d_tangent_s + a_rs * d_local.row(0) + a_ss * d_local.row(1);
    const Mat3     projector      = Mat3::Identity() - normal * normal.transpose();
    const LocalMap d_normal       = sign / jacobian * projector * (skew(a_r) * d_a_s - skew(a_s) * d_a_r);
    const LocalRow d_gap          = normal.transpose() * d_point_offset + offset.transpose() * d_normal;

    // Node weights w = (1, -N_k) of the gap; force f = eps min(0, g) w n
    const Precision contact = std::min(gap, Precision(0));

    LocalVector force;
    LocalMatrix tangent;

    for (Index b = 0; b <= N; ++b) {
        const Precision weight   = b == 0 ? Precision(1) : -shape(b - 1);
        const LocalRow  d_weight = b == 0 ? LocalRow(LocalRow::Zero())
                                          : LocalRow(-(dshape(b - 1, 0) * d_local.row(0) + dshape(b - 1, 1) * d_local.row(1)));

        force  .template segment<3>(3 * b)          = penalty * contact * weight * normal;
        tangent.template block<3, n_dofs>(3 * b, 0) = penalty * (weight  * normal * d_gap
                                                               + contact * normal * d_weight
                                                               + contact * weight * d_normal);
    }

    std::vector<Index> nodes {slave_node};
    for (Index k = 0; k < N; ++k) {
        nodes.push_back(surface.nodes()[k]);
    }

    scatter(nodes, DynamicVector(force), DynamicMatrix(tangent), system_nodal_dofs, nodal_forces, triplets);
}

void NodeToSurfaceContact::assemble(model::SystemDofs& system_nodal_dofs,
                                    model::ModelData&  model_data,
                                    model::NodeData&   nodal_forces,
                                    TripletList&       triplets) const {
    logging::error(model_data.positions != nullptr,
        "CONTACT: POSITION field is not set");

    // Closest points within this natural-coordinate distance of the facet
    // boundary and with this relative tangential offset count as normal
    constexpr Precision domain_tolerance = Precision(1e-9);
    constexpr Precision normal_tolerance = Precision(1e-7);

    const model::Field& X        = *model_data.positions;
    const auto&         surfaces = model_data.surfaces;

    std::vector<Index> slaves(slave_nodes->begin(), slave_nodes->end());
    std::sort(slaves.begin(), slaves.end());
    slaves.erase(std::unique(slaves.begin(), slaves.end()), slaves.end());

    for (const Index node : slaves) {
        if (node < 0 || node >= X.rows) continue;

        const Vec3 position = X.row_vec3(node);
        if (!position.allFinite()) continue;

        // Closest normal projection onto a master facet within DISTANCE.
        // Nodes of the facet itself are never its own contact partners.
        Index     best_id       = -1;
        Precision best_distance = search_distance;
        Vec2      best_local    = Vec2::Zero();

        for (const Index id : *master_surfaces) {
            if (id < 0 || id >= static_cast<Index>(surfaces.size()) || !surfaces[id]) continue;

            const auto& surface = surfaces[id];
            if (std::find(surface->begin(), surface->end(), node) != surface->end()) continue;

            const Vec2 local = surface->global_to_local(position, X, false);
            if (!local.allFinite()) continue;

            const Precision r      = local(0);
            const Precision s      = local(1);
            const bool      inside = surface->n_nodes == 3 || surface->n_nodes == 6
                ? r >= -domain_tolerance && s >= -domain_tolerance && r + s <= Precision(1) + domain_tolerance
                : std::abs(r) <= Precision(1) + domain_tolerance && std::abs(s) <= Precision(1) + domain_tolerance;
            if (!inside) continue;

            const Vec3 offset = position - surface->local_to_global(local, X);
            Vec3       normal = surface->normal(X, local);
            if (!offset.allFinite() || !normal.allFinite() || normal.norm() <= Precision(1e-14)) continue;
            normal.normalize();

            const Precision distance = offset.norm();
            if ((offset - offset.dot(normal) * normal).norm() > normal_tolerance * std::max(Precision(1), distance)) continue;

            // Ties keep the first facet for deterministic partners
            if (distance > best_distance || (best_id >= 0 && distance == best_distance)) continue;

            best_id       = id;
            best_distance = distance;
            best_local    = local;
        }

        if (best_id < 0) continue;

        const auto& master = surfaces[best_id];
        const auto  typed  = [&](auto size) {
            constexpr Index N = decltype(size)::value;
            this->template assemble_pair<N>(static_cast<const model::Surface<N>&>(*master),
                                            node, best_local, X, system_nodal_dofs, nodal_forces, triplets);
        };

        switch (master->n_nodes) {
            case 3: typed(std::integral_constant<Index, 3>{}); break;
            case 4: typed(std::integral_constant<Index, 4>{}); break;
            case 6: typed(std::integral_constant<Index, 6>{}); break;
            case 8: typed(std::integral_constant<Index, 8>{}); break;
            default:
                logging::error(false,
                    "CONTACT: unsupported master surface with ", master->n_nodes, " nodes");
        }
    }
}

} // namespace fem::constraint
