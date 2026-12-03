/**
 * Frictionless nodal penalty contact local residual and tangent.
 * Restores the projection/normal linearization from 572c34c, adapted to
 * the current SystemDofs and surface interface. Included only by contact.cpp.
 */
#pragma once
#include "../../model/geometry/surface/surface.h"
#include <cstdint>

namespace fem::constraint::node_contact_detail {
namespace {
constexpr Precision maximum_projection_derivative_norm = Precision(5000);
enum class ProjectionMode {
    Interior,
    Edge,
    Corner
};

struct ProjectionInfo {
    ProjectionMode mode           = ProjectionMode::Interior;
    Vec2           edge_direction = Vec2::Zero();
};

struct ContactDiagnostics {
    Index slave_nodes             = 0;
    Index candidate_surfaces      = 0;
    Index maximum_candidates      = 0;
    Index zero_candidate_slaves   = 0;
    Index valid_projections       = 0;
    Index invalid_projections     = 0;
    Index distance_rejections     = 0;
    Index no_partner              = 0;
    Index open_closest_partner    = 0;
    Index active_contacts         = 0;
    Index interior_consistent     = 0;
    Index interior_fallback       = 0;
    Index edge_consistent         = 0;
    Index edge_fallback           = 0;
    Index corner_direct           = 0;
    Index activations             = 0;
    Index deactivations           = 0;
    Index partner_switches        = 0;

    Precision maximum_penetration            = Precision(0);
    Precision maximum_closest_distance       = Precision(0);
    Precision maximum_slave_force            = Precision(0);
    Precision slave_force_squared_sum        = Precision(0);
    Precision minimum_surface_jacobian       = std::numeric_limits<Precision>::infinity();
    Precision minimum_interior_hessian_ratio = std::numeric_limits<Precision>::infinity();
    Precision minimum_edge_hessian_ratio     = std::numeric_limits<Precision>::infinity();
    Precision maximum_projection_derivative  = Precision(0);
    Precision maximum_raw_asymmetry          = Precision(0);
    Precision maximum_local_tangent_norm     = Precision(0);

    Index             worst_slave   = Index(-1);
    Index             worst_surface = Index(-1);
    Vec2           worst_local   = Vec2::Zero();
    ProjectionMode worst_mode    = ProjectionMode::Interior;
    Precision      worst_gap     = Precision(0);
    Precision      worst_distance = Precision(0);

    std::uint64_t signature = 1469598103934665603ull;
};
struct PenaltyLaw {
    Precision value      = Precision(0);
    Precision derivative = Precision(0);
};

PenaltyLaw evaluate_penalty_law(Precision gap) {
    return gap <= Precision(1e-10)
        ? PenaltyLaw{std::min(gap, Precision(0)), Precision(1)}
        : PenaltyLaw{};
}

void add_translational_force(
    model::NodeData& nodal_forces,
    Index               node_id,
    const Vec3&      force
) {
    const Index row = static_cast<Index>(node_id);

    for (Index component = 0; component < 3; ++component) {
        nodal_forces(row, component) += force(component);
    }
}

Mat3 skew(const Vec3& vector) {
    Mat3 matrix;

    matrix << Precision(0), -vector(2),     vector(1),
                 vector(2), Precision(0), -vector(0),
                -vector(1),     vector(0), Precision(0);

    return matrix;
}

bool projection_is_inside_closed_domain(
    Index       number_of_nodes,
    const Vec2& local
) {
    constexpr Precision tolerance = Precision(1e-9);

    if (number_of_nodes == 3 || number_of_nodes == 6) {
        const Precision r = local(0);
        const Precision s = local(1);

        return r >= -tolerance &&
               s >= -tolerance &&
               r + s <= Precision(1) + tolerance;
    }

    if (number_of_nodes == 4 || number_of_nodes == 8) {
        const Precision r = local(0);
        const Precision s = local(1);

        return r >= Precision(-1) - tolerance &&
               r <= Precision( 1) + tolerance &&
               s >= Precision(-1) - tolerance &&
               s <= Precision( 1) + tolerance;
    }

    return false;
}

ProjectionInfo classify_projection(
    Index       number_of_nodes,
    const Vec2& local
) {
    constexpr Precision edge_tolerance = Precision(1e-7);

    ProjectionInfo info;

    if (number_of_nodes == 3 || number_of_nodes == 6) {
        const Precision r = local(0);
        const Precision s = local(1);
        const Precision t = Precision(1) - r - s;

        const bool on_r_edge = std::abs(r) <= edge_tolerance;
        const bool on_s_edge = std::abs(s) <= edge_tolerance;
        const bool on_t_edge = std::abs(t) <= edge_tolerance;

        /*
         * A clipped projection on two natural boundaries is a true patch
         * corner. Treating it as an edge gives the Newton tangent a spurious
         * one-dimensional sliding direction along an edge endpoint and can
         * drive the line search into a non-smooth contact branch.
         */
        if ((on_r_edge ? 1 : 0) +
            (on_s_edge ? 1 : 0) +
            (on_t_edge ? 1 : 0) >= 2) {
            info.mode = ProjectionMode::Corner;
            return info;
        }

        if (on_r_edge) {
            info.mode           = ProjectionMode::Edge;
            info.edge_direction = Vec2(Precision(0), Precision(1));
            return info;
        }

        if (on_s_edge) {
            info.mode           = ProjectionMode::Edge;
            info.edge_direction = Vec2(Precision(1), Precision(0));
            return info;
        }

        if (on_t_edge) {
            info.mode           = ProjectionMode::Edge;
            info.edge_direction = Vec2(Precision(1), Precision(-1));
            return info;
        }

        info.mode = ProjectionMode::Interior;
        return info;
    }

    if (number_of_nodes == 4 || number_of_nodes == 8) {
        const Precision r = local(0);
        const Precision s = local(1);

        const bool on_r_min_edge = std::abs(r + Precision(1)) <= edge_tolerance;
        const bool on_r_max_edge = std::abs(r - Precision(1)) <= edge_tolerance;
        const bool on_s_min_edge = std::abs(s + Precision(1)) <= edge_tolerance;
        const bool on_s_max_edge = std::abs(s - Precision(1)) <= edge_tolerance;

        /*
         * A point on two quadrilateral boundaries is constrained to a corner.
         * The corner branch intentionally uses a zero projection derivative and
         * the patch-averaged corner normal, which is more conservative than an
         * artificial edge tangent through the endpoint.
         */
        const bool on_r_edge = on_r_min_edge || on_r_max_edge;
        const bool on_s_edge = on_s_min_edge || on_s_max_edge;

        if (on_r_edge && on_s_edge) {
            info.mode = ProjectionMode::Corner;
            return info;
        }

        if (on_r_min_edge || on_r_max_edge) {
            info.mode           = ProjectionMode::Edge;
            info.edge_direction = Vec2(Precision(0), Precision(1));
            return info;
        }

        if (on_s_min_edge || on_s_max_edge) {
            info.mode           = ProjectionMode::Edge;
            info.edge_direction = Vec2(Precision(1), Precision(0));
            return info;
        }

        info.mode = ProjectionMode::Interior;
        return info;
    }

    info.mode = ProjectionMode::Corner;
    return info;
}

template<Index N>
void scatter_contact_tangent(
    const std::array<Index, N + 1>&                    node_ids,
    const StaticMatrix<3 * (N + 1), 3 * (N + 1)>& tangent,
    model::SystemDofs&                                   system_nodal_dofs,
    TripletList&                                    triplets
) {
    constexpr Index local_nodes = N + 1;
    constexpr Index local_dofs  = 3 * local_nodes;

    std::array<int, local_dofs> global_dofs{};

    for (Index local_node = 0; local_node < local_nodes; ++local_node) {
        const Index node_id = node_ids[static_cast<std::size_t>(local_node)];

        for (Index component = 0; component < 3; ++component) {
            const Index local_dof = 3 * local_node + component;

            global_dofs[static_cast<std::size_t>(local_dof)] =
                system_nodal_dofs(node_id, component);
        }
    }

    for (Index local_row = 0; local_row < local_dofs; ++local_row) {
        const int global_row =
            global_dofs[static_cast<std::size_t>(local_row)];

        if (global_row < 0) {
            continue;
        }

        for (Index local_col = 0; local_col < local_dofs; ++local_col) {
            const int global_col =
                global_dofs[static_cast<std::size_t>(local_col)];

            if (global_col < 0) {
                continue;
            }

            const Precision value = tangent(local_row, local_col);

            if (std::abs(value) <= Precision(1e-14)) {
                continue;
            }

            triplets.emplace_back(global_row, global_col, value);
        }
    }
}

template<Index N>
void assemble_contact_pair(
    const model::Surface<N>& surface,
    Index                       slave_node_id,
    const Vec2&              master_local,
    const ProjectionInfo&    projection_info,
    Precision                penalty,
    Precision                clearance,
    Precision                slave_weight,
    bool                     flip_normal,
    model::SystemDofs&            system_nodal_dofs,
    const model::Field&      node_coords,
    model::NodeData&         nodal_forces,
    TripletList&             triplets,
    ContactDiagnostics&      diagnostics
) {
    constexpr Index local_nodes = N + 1;
    constexpr Index local_dofs  = 3 * local_nodes;

    using LocalMatrix   = StaticMatrix<local_dofs, local_dofs>;
    using LocalRow      = StaticMatrix<1, local_dofs>;
    using LocalMap      = StaticMatrix<3, local_dofs>;
    using ProjectionMap = StaticMatrix<2, local_dofs>;

    const Precision r = master_local(0);
    const Precision s = master_local(1);

    const StaticMatrix<N, 1> shape =
        surface.shape_function(r, s);

    const StaticMatrix<N, 2> shape_derivative =
        surface.shape_derivative(r, s);

    const StaticMatrix<N, 3> shape_second_derivative =
        surface.shape_second_derivative(r, s);

    const StaticMatrix<N, 3> master_coordinates =
        surface.node_coords_global(node_coords);

    const Vec3 slave_position =
        node_coords.row_vec3(static_cast<Index>(slave_node_id));

    const Vec3 master_position =
        master_coordinates.transpose() * shape;

    const Vec3 difference =
        slave_position - master_position;

    const StaticMatrix<3, 2> first =
        master_coordinates.transpose() * shape_derivative;

    const Vec3 tangent_r = first.col(0);
    const Vec3 tangent_s = first.col(1);

    const StaticMatrix<3, 3> second =
        master_coordinates.transpose() * shape_second_derivative;

    const Vec3 tangent_rr = second.col(0);
    const Vec3 tangent_ss = second.col(1);
    const Vec3 tangent_rs = second.col(2);

    const Vec3 normal_unnormalized =
        tangent_r.cross(tangent_s);

    const Precision surface_jacobian =
        normal_unnormalized.norm();

    diagnostics.minimum_surface_jacobian =
        std::min(
            diagnostics.minimum_surface_jacobian,
            surface_jacobian
        );

    logging::error(
        std::isfinite(surface_jacobian) &&
        surface_jacobian > Precision(1e-14),
        "CONTACT: singular master-surface Jacobian"
    );

    const Vec3 normal_base =
        normal_unnormalized / surface_jacobian;

    const Vec3 normal =
        flip_normal ? -normal_base : normal_base;

    const Precision gap =
        difference.dot(normal) - clearance;

    std::array<Index, local_nodes> local_node_ids{};
    local_node_ids[0] = slave_node_id;

    for (Index master_node = 0; master_node < N; ++master_node) {
        local_node_ids[static_cast<std::size_t>(master_node + 1)] =
            surface.nodes()[master_node];
    }

    const PenaltyLaw contact_law =
        evaluate_penalty_law(gap);

    if (gap > Precision(1e-10)) {
        return;
    }

    const Precision contact_scale =
        slave_weight * penalty;

    const Vec3 slave_force =
        contact_scale * contact_law.value * normal;

    add_translational_force(
        nodal_forces,
        slave_node_id,
        slave_force
    );

    for (Index master_node = 0; master_node < N; ++master_node) {
        add_translational_force(
            nodal_forces,
            surface.nodes()[master_node],
            -shape(master_node) * slave_force
        );
    }

    LocalMap direct_difference = LocalMap::Zero();
    direct_difference.template block<3, 3>(0, 0) = Mat3::Identity();

    LocalMap direct_tangent_r = LocalMap::Zero();
    LocalMap direct_tangent_s = LocalMap::Zero();

    for (Index master_node = 0; master_node < N; ++master_node) {
        const Index column_offset = 3 * (master_node + 1);

        direct_difference.template block<3, 3>(0, column_offset) =
            -shape(master_node) * Mat3::Identity();

        direct_tangent_r.template block<3, 3>(0, column_offset) =
            shape_derivative(master_node, 0) * Mat3::Identity();

        direct_tangent_s.template block<3, 3>(0, column_offset) =
            shape_derivative(master_node, 1) * Mat3::Identity();
    }

    ProjectionMap projection_derivative = ProjectionMap::Zero();
    bool          projection_linearization_valid = false;

    if (projection_info.mode == ProjectionMode::Interior) {
        StaticMatrix<2, 2> projection_hessian;

        projection_hessian(0, 0) =
            tangent_r.dot(tangent_r) - difference.dot(tangent_rr);

        projection_hessian(1, 1) =
            tangent_s.dot(tangent_s) - difference.dot(tangent_ss);

        projection_hessian(0, 1) =
            tangent_r.dot(tangent_s) - difference.dot(tangent_rs);

        projection_hessian(1, 0) =
            projection_hessian(0, 1);

        ProjectionMap projection_rhs;

        projection_rhs.row(0) =
            tangent_r.transpose() * direct_difference +
            difference.transpose() * direct_tangent_r;

        projection_rhs.row(1) =
            tangent_s.transpose() * direct_difference +
            difference.transpose() * direct_tangent_s;

        const Precision scale =
            std::max(projection_hessian.norm(), Precision(1e-16));

        const Precision determinant_tolerance =
            Precision(1e-14) * scale * scale;

        if (projection_hessian.allFinite()) {
            diagnostics.minimum_interior_hessian_ratio =
                std::min(
                    diagnostics.minimum_interior_hessian_ratio,
                    projection_hessian.determinant() / (scale * scale)
                );
        }

        const bool valid_hessian =
            projection_hessian.allFinite() &&
            projection_hessian(0, 0) > Precision(0) &&
            projection_hessian.determinant() > determinant_tolerance;

        if (valid_hessian) {
            const Eigen::LDLT<StaticMatrix<2, 2>> solver(
                projection_hessian
            );

            if (solver.info() == Eigen::Success) {
                const ProjectionMap candidate =
                    solver.solve(projection_rhs);

                if (candidate.allFinite()) {
                    projection_derivative          = candidate;
                    projection_linearization_valid = true;
                }
            }
        }
    } else if (projection_info.mode == ProjectionMode::Edge) {
        const Vec2 edge_direction =
            projection_info.edge_direction;

        const StaticMatrix<N, 1> edge_shape_derivative =
            shape_derivative * edge_direction;

        const Vec3 edge_tangent =
            first * edge_direction;

        const Precision dr = edge_direction(0);
        const Precision ds = edge_direction(1);

        const Vec3 edge_curvature =
            dr * dr * tangent_rr +
            ds * ds * tangent_ss +
            Precision(2) * dr * ds * tangent_rs;

        LocalMap direct_edge_tangent = LocalMap::Zero();

        for (Index master_node = 0; master_node < N; ++master_node) {
            const Index column_offset = 3 * (master_node + 1);

            direct_edge_tangent.template block<3, 3>(0, column_offset) =
                edge_shape_derivative(master_node) * Mat3::Identity();
        }

        const LocalRow edge_rhs =
            edge_tangent.transpose() * direct_difference +
            difference.transpose() * direct_edge_tangent;

        const Precision edge_hessian =
            edge_tangent.squaredNorm() -
            difference.dot(edge_curvature);

        const Precision edge_scale =
            std::max(edge_tangent.squaredNorm(), Precision(1e-16));

        if (std::isfinite(edge_hessian)) {
            diagnostics.minimum_edge_hessian_ratio =
                std::min(
                    diagnostics.minimum_edge_hessian_ratio,
                    edge_hessian / edge_scale
                );
        }

        if (std::isfinite(edge_hessian) &&
            edge_hessian > Precision(1e-12) * edge_scale) {
            const LocalRow eta_derivative =
                edge_rhs / edge_hessian;

            projection_derivative =
                edge_direction * eta_derivative;

            projection_linearization_valid =
                projection_derivative.allFinite();
        }
    }

    /*
     * Very small or nearly edge-aligned master facets can produce a formally
     * finite closest-point derivative with a huge natural-coordinate norm. In
     * that case the contact residual remains well defined, but the Newton
     * tangent overpredicts the motion of the projected point and drives the
     * line search into a non-smooth branch. Falling back to a fixed-local
     * linearization keeps the partner and contact force unchanged while using a
     * more conservative small-sliding tangent for this pair.
     */
    if (projection_linearization_valid &&
        projection_derivative.norm() > maximum_projection_derivative_norm) {
        projection_derivative              = ProjectionMap::Zero();
        projection_linearization_valid     = false;
    }

    switch (projection_info.mode) {
        case ProjectionMode::Interior:
            if (projection_linearization_valid) {
                ++diagnostics.interior_consistent;
            } else {
                ++diagnostics.interior_fallback;
            }
            break;

        case ProjectionMode::Edge:
            if (projection_linearization_valid) {
                ++diagnostics.edge_consistent;
            } else {
                ++diagnostics.edge_fallback;
            }
            break;

        case ProjectionMode::Corner:
            ++diagnostics.corner_direct;
            break;
    }

    diagnostics.maximum_projection_derivative =
        std::max(
            diagnostics.maximum_projection_derivative,
            projection_derivative.norm()
        );

    StaticMatrix<3, 2> surface_tangents;
    surface_tangents.col(0) = tangent_r;
    surface_tangents.col(1) = tangent_s;

    const LocalMap difference_derivative =
        direct_difference -
        surface_tangents * projection_derivative;

    const LocalMap tangent_r_derivative =
        direct_tangent_r +
        tangent_rr * projection_derivative.row(0) +
        tangent_rs * projection_derivative.row(1);

    const LocalMap tangent_s_derivative =
        direct_tangent_s +
        tangent_rs * projection_derivative.row(0) +
        tangent_ss * projection_derivative.row(1);

    const Mat3 normal_projector =
        Mat3::Identity() - normal_base * normal_base.transpose();

    const LocalMap normal_derivative_base =
        normal_projector / surface_jacobian *
        (
            -skew(tangent_s) * tangent_r_derivative +
             skew(tangent_r) * tangent_s_derivative
        );

    const LocalMap normal_derivative =
        flip_normal ? -normal_derivative_base : normal_derivative_base;

    const LocalRow gap_derivative =
        normal.transpose() * difference_derivative +
        difference.transpose() * normal_derivative;

    LocalMatrix contact_tangent = LocalMatrix::Zero();

    for (Index local_node = 0; local_node < local_nodes; ++local_node) {
        Precision weight = Precision(1);
        LocalRow weight_derivative = LocalRow::Zero();

        if (local_node > 0) {
            const Index master_node = local_node - 1;

            weight = -shape(master_node);

            weight_derivative = -(
                shape_derivative(master_node, 0) *
                    projection_derivative.row(0) +
                shape_derivative(master_node, 1) *
                    projection_derivative.row(1)
            );
        }

        const LocalMap force_derivative =
            contact_scale *
            (
                weight * normal *
                    (contact_law.derivative * gap_derivative) +
                contact_law.value * normal * weight_derivative +
                contact_law.value * weight * normal_derivative
            );

        contact_tangent.template block<3, local_dofs>(
            3 * local_node,
            0
        ) = force_derivative;
    }

    logging::error(
        contact_tangent.allFinite(),
        "CONTACT: non-finite local contact tangent"
    );

    const Precision tangent_norm =
        contact_tangent.norm();

    const Precision raw_asymmetry =
        (contact_tangent - contact_tangent.transpose()).norm() /
        std::max(tangent_norm, std::numeric_limits<Precision>::epsilon());

    diagnostics.maximum_raw_asymmetry =
        std::max(
            diagnostics.maximum_raw_asymmetry,
            raw_asymmetry
        );

    diagnostics.maximum_local_tangent_norm =
        std::max(
            diagnostics.maximum_local_tangent_norm,
            tangent_norm
        );

    scatter_contact_tangent<N>(
        local_node_ids,
        contact_tangent,
        system_nodal_dofs,
        triplets
    );
}

void dispatch_contact_pair(
    const model::SurfaceInterface::Ptr& surface,
    Index                                  slave_node_id,
    const Vec2&                         master_local,
    const ProjectionInfo&               projection_info,
    Precision                           penalty,
    Precision                           clearance,
    Precision                           slave_weight,
    bool                                flip_normal,
    model::SystemDofs&                       system_nodal_dofs,
    const model::Field&                 node_coords,
    model::NodeData&                    nodal_forces,
    TripletList&                        triplets,
    ContactDiagnostics&                 diagnostics
) {
    switch (surface->n_nodes) {
        case 3: {
            const auto* typed_surface =
                dynamic_cast<const model::Surface<3>*>(surface.get());

            logging::error(
                typed_surface != nullptr,
                "CONTACT: failed to cast three-node master surface"
            );

            assemble_contact_pair<3>(
                *typed_surface,
                slave_node_id,
                master_local,
                projection_info,
                penalty,
                clearance,
                slave_weight,
                flip_normal,
                system_nodal_dofs,
                node_coords,
                nodal_forces,
                triplets,
                diagnostics
            );
            return;
        }

        case 4: {
            const auto* typed_surface =
                dynamic_cast<const model::Surface<4>*>(surface.get());

            logging::error(
                typed_surface != nullptr,
                "CONTACT: failed to cast four-node master surface"
            );

            assemble_contact_pair<4>(
                *typed_surface,
                slave_node_id,
                master_local,
                projection_info,
                penalty,
                clearance,
                slave_weight,
                flip_normal,
                system_nodal_dofs,
                node_coords,
                nodal_forces,
                triplets,
                diagnostics
            );
            return;
        }

        case 6: {
            const auto* typed_surface =
                dynamic_cast<const model::Surface<6>*>(surface.get());

            logging::error(
                typed_surface != nullptr,
                "CONTACT: failed to cast six-node master surface"
            );

            assemble_contact_pair<6>(
                *typed_surface,
                slave_node_id,
                master_local,
                projection_info,
                penalty,
                clearance,
                slave_weight,
                flip_normal,
                system_nodal_dofs,
                node_coords,
                nodal_forces,
                triplets,
                diagnostics
            );
            return;
        }

        case 8: {
            const auto* typed_surface =
                dynamic_cast<const model::Surface<8>*>(surface.get());

            logging::error(
                typed_surface != nullptr,
                "CONTACT: failed to cast eight-node master surface"
            );

            assemble_contact_pair<8>(
                *typed_surface,
                slave_node_id,
                master_local,
                projection_info,
                penalty,
                clearance,
                slave_weight,
                flip_normal,
                system_nodal_dofs,
                node_coords,
                nodal_forces,
                triplets,
                diagnostics
            );
            return;
        }

        default:
            logging::error(
                false,
                "CONTACT: unsupported master surface with ",
                surface->n_nodes,
                " nodes"
            );
    }
}

} // namespace
} // namespace fem::constraint::node_contact_detail
