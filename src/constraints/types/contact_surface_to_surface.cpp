/**
 * @file contact_surface_to_surface.cpp
 * @brief Implements frictionless segment-based mortar penalty contact.
 *
 * Assembly works directly on current nodal positions:
 *
 * 1. split all facets into node triangles (S6/S8 through their midside nodes),
 * 2. project facing master triangles onto the plane of each slave triangle,
 * 3. clip them against the slave triangle and integrate the overlap,
 * 4. evaluate the gap to the nearest facing master at every quadrature point,
 * 5. accumulate the weighted nodal gap integral c_i and its gradient H_i,
 * 6. apply g_i = c_i / S_i and p_i = eps max(0, -g_i).
 *
 * With the slave support S_i = int W_i dA the penalty energy is
 *
 *     Pi = 1/2 eps sum_i S_i <-g_i>^2,
 *
 * which gives the residual f = eps sum_i min(0, g_i) H_i and the
 * frozen-geometry tangent K = eps sum_i H_i H_i^T / S_i of active nodes.
 * Derivatives of normals and segmentation are not part of the tangent.
 *
 * @see contact_surface_to_surface.h
 *
 * @author Finn Eggers
 * @date 03.12.2026
 */

#include "contact_surface_to_surface.h"

#include "../../core/config.h"
#include "../../core/logging.h"
#include "../../math/quadrature.h"
#include "../../model/geometry/surface/surface_interface.h"
#include "../../model/geometry/surface/surface_polygon.h"
#include "../../model/model_data.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <utility>
#include <vector>

#ifdef _OPENMP
    #include <omp.h>
#endif

namespace fem::constraint {

SurfaceToSurfaceContact::SurfaceToSurfaceContact(model::SurfaceRegion::Ptr master,
                                                 model::SurfaceRegion::Ptr slave,
                                                 Precision                 max_distance,
                                                 Precision                 penalty_stiffness,
                                                 Precision                 contact_clearance,
                                                 bool                      flip_master_normal)
    : Contact(std::move(master), max_distance, penalty_stiffness, contact_clearance, flip_master_normal),
      slave_surfaces(std::move(slave)) {
    logging::error(slave_surfaces != nullptr && slave_surfaces->size() > 0,
        "CONTACT: slave surface region is empty or undefined");
}

void SurfaceToSurfaceContact::assemble(model::SystemDofs& system_nodal_dofs,
                                       model::ModelData&  model_data,
                                       model::NodeData&   nodal_forces,
                                       TripletList&       triplets) const {
    logging::error(model_data.positions != nullptr,
        "CONTACT: POSITION field is not set");

    // Facing surfaces have opposite outward normals. The weak threshold keeps
    // moderately curved pairs and rejects side and back faces.
    constexpr Precision opposing_normal_dot = Precision(-0.1);
    constexpr Precision tolerance           = Precision(1e-12);

    const model::Field& X        = *model_data.positions;
    const auto&         surfaces = model_data.surfaces;

    const math::quadrature::Quadrature quadrature {
        math::quadrature::DOMAIN_ISO_TRI,
        math::quadrature::ORDER_QUARTIC
    };

    // Flat triangle spanned by three nodes of one facet
    struct Triangle {
        Index                surface_id;
        std::array<Index, 3> nodes;
        std::array<Vec2, 3>  local;
        std::array<Vec3, 3>  points;
        Vec3                 normal;
        Vec3                 lower;
        Vec3                 upper;
        Precision            area;
    };

    // Splits one facet into node triangles. Quadratic facets are split through
    // their midside nodes so every triangle vertex carries a nodal weight.
    const auto triangulate = [&](Index surface_id, bool flip, std::vector<Triangle>& triangles) {
        if (surface_id < 0 || surface_id >= static_cast<Index>(surfaces.size()) || !surfaces[surface_id]) return;

        const auto&         surface = surfaces[surface_id];
        const DynamicMatrix natural = surface->node_coords_natural();

        std::vector<std::array<Index, 3>> splits;
        switch (surface->n_nodes) {
            case 3: splits = {{0, 1, 2}};                                                   break;
            case 4: splits = {{0, 1, 2}, {0, 2, 3}};                                        break;
            case 6: splits = {{0, 3, 5}, {3, 1, 4}, {5, 4, 2}, {3, 4, 5}};                  break;
            case 8: splits = {{0, 4, 7}, {4, 1, 5}, {5, 2, 6}, {7, 6, 3}, {4, 5, 6}, {4, 6, 7}}; break;
            default: return;
        }

        for (const auto& split : splits) {
            Triangle triangle;
            triangle.surface_id = surface_id;
            for (Index k = 0; k < 3; ++k) {
                triangle.nodes [k] = surface->nodes()[split[k]];
                triangle.local [k] = natural.row(split[k]).transpose();
                triangle.points[k] = X.row_vec3(triangle.nodes[k]);
            }

            const Vec3 edge_1 = triangle.points[1] - triangle.points[0];
            const Vec3 edge_2 = triangle.points[2] - triangle.points[0];
            const Vec3 cross  = edge_1.cross(edge_2);

            if (!cross.allFinite() ||
                cross.norm() <= tolerance * (edge_1.squaredNorm() + edge_2.squaredNorm())) continue;

            triangle.normal = (flip ? Precision(-1) : Precision(1)) * cross.normalized();
            triangle.area   = Precision(0.5) * cross.norm();
            triangle.lower  = triangle.points[0].cwiseMin(triangle.points[1]).cwiseMin(triangle.points[2]);
            triangle.upper  = triangle.points[0].cwiseMax(triangle.points[1]).cwiseMax(triangle.points[2]);
            triangles.push_back(triangle);
        }
    };

    // Barycentric coordinates of a plane point, NaN for degenerate triangles
    const auto barycentric = [](const Vec2& point, const std::array<Vec2, 3>& triangle) -> Vec3 {
        const Vec2      edge_r      = triangle[1] - triangle[0];
        const Vec2      edge_s      = triangle[2] - triangle[0];
        const Vec2      offset      = point       - triangle[0];
        const Precision denominator = edge_r(0) * edge_s(1) - edge_r(1) * edge_s(0);

        if (std::abs(denominator) <= Precision(1e-300)) {
            return Vec3::Constant(std::numeric_limits<Precision>::quiet_NaN());
        }

        const Precision l1 = (offset(0) * edge_s(1) - offset(1) * edge_s(0)) / denominator;
        const Precision l2 = (edge_r(0) * offset(1) - edge_r(1) * offset(0)) / denominator;
        return Vec3(Precision(1) - l1 - l2, l1, l2);
    };

    const auto inside = [](const Vec3& lambda) {
        return lambda.allFinite() && lambda.minCoeff() >= Precision(-1e-10);
    };

    std::vector<Triangle> masters;
    for (const Index master_id : *master_surfaces) {
        triangulate(master_id, flip_normal, masters);
    }

    // Weighted gap integral c_i, coverage, support S_i and gradient H_i of one slave node
    struct NodeConstraint {
        Precision             support  = Precision(0);
        Precision             coverage = Precision(0);
        Precision             gap      = Precision(0);
        std::map<Index, Vec3> gradient;
    };

    const auto add_gradient = [](NodeConstraint& constraint, Index node, const Vec3& value) {
        constraint.gradient.try_emplace(node, Vec3::Zero()).first->second += value;
    };

    // Every slave facet owns its partial constraints, so workers need no locks
    // and the later reduction runs in deterministic slave order.
    const Index                                  n_slaves = slave_surfaces->size();
    std::vector<std::map<Index, NodeConstraint>> slave_constraints(n_slaves);

#ifdef _OPENMP
    const Index n_threads = std::max<Index>(1, std::min<Index>(global_config.max_threads, n_slaves));
    #pragma omp parallel for schedule(dynamic) num_threads(n_threads)
#endif
    for (Index slave_index = 0; slave_index < n_slaves; ++slave_index) {
        const Index slave_id = slave_surfaces->at(slave_index);

        std::vector<Triangle> slave_triangles;
        triangulate(slave_id, false, slave_triangles);
        if (slave_triangles.empty()) continue;

        const auto& slave       = surfaces[slave_id];
        auto&       constraints = slave_constraints[slave_index];

        for (const Triangle& s : slave_triangles) {
            for (Index k = 0; k < 3; ++k) {
                constraints[s.nodes[k]].support += s.area / Precision(3);
            }

            // Common plane of this slave triangle; slave vertices are CCW in it
            const Vec3 axis_1 = (s.points[1] - s.points[0]).normalized();
            const Vec3 axis_2 = s.normal.cross(axis_1);
            const auto project = [&](const Vec3& point) -> Vec2 {
                const Vec3 offset = point - s.points[0];
                return Vec2(offset.dot(axis_1), offset.dot(axis_2));
            };

            const std::array<Vec2, 3> slave_plane {project(s.points[0]), project(s.points[1]), project(s.points[2])};
            const SurfacePolygon<3>   slave_polygon {slave_plane[0], slave_plane[1], slave_plane[2]};

            // Facing master triangles overlapping the slave triangle in the plane
            struct Segment {
                const Triangle*     master;
                std::array<Vec2, 3> plane;
                SurfacePolygon<6>   overlap;
            };
            std::vector<Segment> segments;

            for (const Triangle& m : masters) {
                if (s.normal.dot(m.normal) > opposing_normal_dot) continue;

                const Vec3 box_gap = (s.lower - m.upper).cwiseMax(m.lower - s.upper).cwiseMax(Precision(0));
                if (box_gap.norm() > search_distance) continue;

                // Facets sharing a node belong to the same mesh region
                const auto& master = surfaces[m.surface_id];
                if (std::any_of(slave->nodes(), slave->nodes() + slave->n_nodes, [&](Index node) {
                        return std::find(master->nodes(), master->nodes() + master->n_nodes, node)
                            != master->nodes() + master->n_nodes;
                    })) continue;

                Segment segment;
                segment.master = &m;
                segment.plane  = {project(m.points[0]), project(m.points[1]), project(m.points[2])};

                SurfacePolygon<3> master_polygon {segment.plane[0], segment.plane[1], segment.plane[2]};
                if (!master_polygon.is_ccw()) master_polygon.flip();

                segment.overlap = master_polygon.intersection(slave_polygon);
                if (segment.overlap.size() < 3 || segment.overlap.area() <= tolerance * s.area) continue;

                segments.push_back(segment);
            }

            // Integrate each overlap polygon by a triangle fan. Several master
            // layers may cover a point; only the nearest one integrates it.
            for (const Segment& segment : segments) {
                const Vec2 origin = segment.overlap[0];

                for (Index fan = 1; fan + 1 < segment.overlap.size(); ++fan) {
                    const Vec2      edge_r   = segment.overlap[fan]     - origin;
                    const Vec2      edge_s   = segment.overlap[fan + 1] - origin;
                    const Precision jacobian = std::abs(edge_r(0) * edge_s(1) - edge_r(1) * edge_s(0));

                    for (Index q = 0; q < quadrature.count(); ++q) {
                        const auto      qp     = quadrature.get_point(q);
                        const Vec2      point  = origin + qp.r * edge_r + qp.s * edge_s;
                        const Precision weight = qp.w * jacobian;

                        // Linear slave weights double as natural coordinate interpolants
                        const Vec3 slave_weights = barycentric(point, slave_plane);
                        if (!inside(slave_weights)) continue;

                        const Vec2 slave_local = slave_weights(0) * s.local[0]
                                               + slave_weights(1) * s.local[1]
                                               + slave_weights(2) * s.local[2];
                        const Vec3 slave_point = slave->local_to_global(slave_local, X);

                        const Segment* best          = nullptr;
                        Precision      best_distance = std::numeric_limits<Precision>::max();
                        Vec2           best_local    = Vec2::Zero();
                        Vec3           best_normal   = Vec3::Zero();
                        Vec3           best_offset   = Vec3::Zero();

                        for (const Segment& candidate : segments) {
                            const Vec3 lambda = barycentric(point, candidate.plane);
                            if (!inside(lambda)) continue;

                            const auto& master       = surfaces[candidate.master->surface_id];
                            const Vec2  master_local = lambda(0) * candidate.master->local[0]
                                                     + lambda(1) * candidate.master->local[1]
                                                     + lambda(2) * candidate.master->local[2];

                            Vec3 normal = master->normal(X, master_local);
                            if (!normal.allFinite() || normal.norm() <= tolerance) continue;
                            normal = (flip_normal ? Precision(-1) : Precision(1)) * normal.normalized();
                            if (s.normal.dot(normal) > opposing_normal_dot) continue;

                            const Vec3      offset   = slave_point - master->local_to_global(master_local, X);
                            const Precision distance = offset.norm();

                            // Ties keep the first candidate for deterministic ownership
                            if (!std::isfinite(distance) || distance > search_distance ||
                                distance >= best_distance - tolerance * std::max(Precision(1), distance)) continue;

                            best          = &candidate;
                            best_distance = distance;
                            best_local    = master_local;
                            best_normal   = normal;
                            best_offset   = offset;
                        }

                        if (best != &segment) continue;

                        const auto&         master = surfaces[segment.master->surface_id];
                        const Precision     gap    = best_offset.dot(best_normal) - clearance;
                        const DynamicVector Ns     = slave ->shape_function(slave_local);
                        const DynamicVector Nm     = master->shape_function(best_local);

                        // c_i += int W_i g dA,  H_i += int W_i (Ns n, -Nm n) dA
                        for (Index k = 0; k < 3; ++k) {
                            const Precision factor = weight * std::max(slave_weights(k), Precision(0));
                            if (factor <= Precision(0)) continue;

                            NodeConstraint& constraint = constraints[s.nodes[k]];
                            constraint.coverage += factor;
                            constraint.gap      += factor * gap;

                            for (Index i = 0; i < slave->n_nodes; ++i) {
                                add_gradient(constraint, slave->nodes()[i],   factor * Ns(i) * best_normal);
                            }
                            for (Index j = 0; j < master->n_nodes; ++j) {
                                add_gradient(constraint, master->nodes()[j], -factor * Nm(j) * best_normal);
                            }
                        }
                    }
                }
            }
        }
    }

    // Reduce partial constraints of all slave facets per slave node
    std::map<Index, NodeConstraint> constraints;
    for (const auto& partial_constraints : slave_constraints) {
        for (const auto& [node, partial] : partial_constraints) {
            NodeConstraint& constraint = constraints[node];
            constraint.support  += partial.support;
            constraint.coverage += partial.coverage;
            constraint.gap      += partial.gap;
            for (const auto& [gradient_node, gradient] : partial.gradient) {
                add_gradient(constraint, gradient_node, gradient);
            }
        }
    }

    // Penalty residual f = eps min(0, g_i) H_i and tangent K = eps / S_i H_i H_i^T
    for (const auto& entry : constraints) {
        const NodeConstraint& constraint = entry.second;
        if (!(constraint.coverage > tolerance * constraint.support) || constraint.gradient.empty()) continue;

        const Precision gap = constraint.gap / constraint.support;
        if (!std::isfinite(gap) || gap > closed_gap_tolerance) continue;

        std::vector<Index> nodes;
        DynamicVector      gradient(3 * static_cast<Index>(constraint.gradient.size()));
        for (const auto& [gradient_node, value] : constraint.gradient) {
            gradient.segment<3>(3 * static_cast<Index>(nodes.size())) = value;
            nodes.push_back(gradient_node);
        }

        const DynamicVector force   = penalty * std::min(gap, Precision(0)) * gradient;
        const DynamicMatrix tangent = penalty / constraint.support * gradient * gradient.transpose();

        scatter(nodes, force, tangent, system_nodal_dofs, nodal_forces, triplets);
    }
}

} // namespace fem::constraint
