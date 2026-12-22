/**
 * @file coupling.cpp
 * @brief Implements the Coupling class for handling kinematic _couplings in FEM.
 *
 * Generates the kinematic and distributing coupling equations and determines
 * the DOFs required at the master node.
 *
 * @see coupling.h
 * @author Finn Eggers
 * @date 04.09.2024
 */

#include "coupling.h"

#include "../../math/vec_util.h"
#include "../../model/model_data.h"

#include <Eigen/Eigenvalues>

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace fem {
namespace constraint {

/**
 * @brief Constructor for the Coupling class.
 *
 * Initializes the coupling constraint with the specified master node, slave nodes,
 * DOFs to couple, and the type of coupling.
 */
Coupling::Coupling(Index master_node, model::NodeRegion::Ptr slave_nodes, Dofs coupled_dofs, CouplingType type)
    : master_node(master_node)
    , slave_nodes(slave_nodes)
    , coupled_dofs(coupled_dofs)
    , type(type) {
    // no-op: reporting pointers set by Model::add_coupling
}

Coupling::Coupling(Index master_node, model::SurfaceRegion::Ptr slave_surfaces, Dofs coupled_dofs, CouplingType type)
    : master_node(master_node)
    , slave_surfaces(slave_surfaces)
    , coupled_dofs(coupled_dofs)
    , type(type) {
    // no-op: reporting pointers set by Model::add_coupling
}

/**
 * @brief Generates the coupling equations for the specified DOFs.
 *
 * @param system_nodal_dofs The global DOF IDs for all nodes in the system.
 * @param model_data Model data holding positions and surfaces.
 * @return Equations The constraint equations of this coupling.
 */
Equations Coupling::get_equations(model::SystemDofs& system_nodal_dofs, model::ModelData& model_data) {
    switch (type) {
        case CouplingType::KINEMATIC : return kinematic_equations   (system_nodal_dofs, model_data);
        case CouplingType::STRUCTURAL: return distributing_equations(system_nodal_dofs, model_data);
    }
    return {};
}

/**
 * @brief Collects the slave nodes of the coupling, sorted and without duplicates.
 */
std::vector<Index> Coupling::slave_node_ids(model::ModelData& model_data) const {
    std::vector<Index> ids{};
    if (slave_nodes != nullptr) {
        for (Index node_id : *slave_nodes) {
            ids.push_back(node_id);
        }
    } else {
        for (Index surface_id : *slave_surfaces) {
            for (Index node_id : *model_data.surfaces[surface_id]) {
                ids.push_back(node_id);
            }
        }
    }
    std::sort(ids.begin(), ids.end());
    ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
    return ids;
}

/**
 * @brief Kinematic coupling: every slave node follows the rigid motion of the master.
 *
 * Rotational DOFs are equated directly. Translational DOFs couple with the
 * master translations and rotations through the lever arm to the master.
 */
Equations Coupling::kinematic_equations(model::SystemDofs& system_nodal_dofs, model::ModelData& model_data) {
    Equations equations {};

    logging::error(model_data.positions != nullptr,
        "positions field not set in model data");
    const auto& node_coords = *model_data.positions;

    const std::vector<Index> ids = slave_node_ids(model_data);

    for (Index slave_node : ids) {
        for (Index i = 0; i < 6; i++) {
            if (coupled_dofs(i)) {
                if (i >= 3) {
                    // Rotational DOFs: couple with a single value
                    auto dof_master = system_nodal_dofs(master_node, i);
                    auto dof_slave  = system_nodal_dofs(slave_node, i);
                    if (dof_slave < 0)
                        continue;
                    if (dof_master < 0)
                        continue;

                    EquationEntry en1 = EquationEntry {slave_node , i, 1.0};
                    EquationEntry en2 = EquationEntry {master_node, i, -1.0};
                    equations.emplace_back(Equation {en1, en2});
                } else {
                    // Translational DOFs: couple with master translations and rotations
                    auto dof_slave = system_nodal_dofs(slave_node, i);
                    if (dof_slave < 0)
                        continue;

                    Index u_dof = (Index) i;
                    Index r1_dof = (Index) ((i + 1) % 3 + 3);
                    Index r2_dof = (Index) ((i + 2) % 3 + 3);

                    const Index slave_idx = slave_node;
                    const Index master_idx = master_node;
                    Precision dz            = node_coords(slave_idx, 2) - node_coords(master_idx, 2);
                    Precision dy            = node_coords(slave_idx, 1) - node_coords(master_idx, 1);
                    Precision dx            = node_coords(slave_idx, 0) - node_coords(master_idx, 0);

                    Precision dr1, dr2;
                    if (i == 0) {
                        dr1 = dz;
                        dr2 = -dy;
                    } else if (i == 1) {
                        dr1 = dx;
                        dr2 = -dz;
                    } else {
                        dr1 = dy;
                        dr2 = -dx;
                    }

                    EquationEntry entry_u     = EquationEntry {master_node, u_dof, 1.0};
                    EquationEntry entry_r1    = EquationEntry {master_node, r1_dof, dr1};
                    EquationEntry entry_r2    = EquationEntry {master_node, r2_dof, dr2};
                    EquationEntry entry_slave = EquationEntry {slave_node , u_dof, -1.0};

                    equations.emplace_back(Equation {entry_r1, entry_r2, entry_slave, entry_u});
                }
            }
        }
    }

    return equations;
}


/**
 * @brief Distributing coupling: the master follows the averaged rigid motion of the slaves.
 *
 * With lever arms r_k = x_k - x_m in the reference configuration, the operator
 *
 *     A = [ I       I      ...  I      ]
 *         [ [r_1]x  [r_2]x ...  [r_n]x ]
 *
 * maps slave forces f to their resultant force and moment about the master.
 * The work-conjugate kinematic relation is
 *
 *     q_m = (A W A^T)^-1 A W u,
 *
 * where W is the identity for node sets and the consistent scalar surface
 * shape-product matrix (repeated for each translation) for surface sets.
 * The transpose maps a master load to equivalent nodal loads, preserving its
 * force and moment resultants for every supported master DOF.
 *
 * A scaled generalized inverse is used for rank-deficient clouds.
 * Only active slave translations enter the relation. One equation is written
 * per coupled master DOF. The coefficients use reference positions and remain
 * constant during the analysis. Unobservable requested master DOFs are rejected.
 */
Equations Coupling::distributing_equations(model::SystemDofs& system_nodal_dofs, model::ModelData& model_data) {
    Equations equations {};

    logging::error(model_data.positions_reference != nullptr,
        "COUPLING: reference positions field not set");
    const auto& positions = *model_data.positions_reference;

    const std::vector<Index> ids = slave_node_ids(model_data);
    const Index              n   = static_cast<Index>(ids.size());

    logging::error(n > 0,
        "COUPLING: distributing coupling has no slave nodes");
    logging::error(!std::binary_search(ids.begin(), ids.end(), master_node),
        "COUPLING: master node ", master_node, " must not be part of its distributing slave region");

    // Resultant operator A; inactive slave DOFs carry no force and get a zero column
    const Vec3    master_pos = positions.row_vec3(master_node);
    DynamicMatrix A          = DynamicMatrix::Zero(6, 3 * n);

    for (Index k = 0; k < n; ++k) {
        const Mat3 lever = math::skew(positions.row_vec3(ids[k]) - master_pos);
        for (Index d = 0; d < 3; ++d) {
            if (system_nodal_dofs(ids[k], d) < 0) continue;
            A(d, 3 * k + d)             = Precision(1);
            A.block<3, 1>(3, 3 * k + d) = lever.col(d);
        }
    }

    // Assemble A W directly from local surface shape-product matrices.
    // No global (3n x 3n) weight matrix is needed.
    DynamicMatrix AW = A;
    if (slave_surfaces != nullptr) {
        AW.setZero();

        // Regions may contain repeated surface IDs. Integrate each face once.
        std::vector<Index> surfaces(slave_surfaces->begin(), slave_surfaces->end());
        std::sort(surfaces.begin(), surfaces.end());
        surfaces.erase(std::unique(surfaces.begin(), surfaces.end()), surfaces.end());

        for (Index surface_id : surfaces) {
            const auto& surface = *model_data.surfaces[surface_id];
            const DynamicMatrix W = surface.integrate_scalar_shape_matrix(
                positions, [](const Vec3&) { return Precision(1); });

            std::vector<Index> columns(surface.n_nodes);
            for (Index i = 0; i < surface.n_nodes; ++i) {
                columns[i] = static_cast<Index>(
                    std::lower_bound(ids.begin(), ids.end(), surface.nodes()[i]) - ids.begin());
            }

            // Restrict both sides of W to active translational DOFs.
            for (Index i = 0; i < surface.n_nodes; ++i) {
                for (Index j = 0; j < surface.n_nodes; ++j) {
                    for (Index d = 0; d < 3; ++d) {
                        if (system_nodal_dofs(ids[columns[j]], d) < 0) continue;
                        AW.col(3 * columns[j] + d) += W(i, j) * A.col(3 * columns[i] + d);
                    }
                }
            }
        }
    }

    // Equilibrate the 6 x 6 Gram matrix before rank detection so that force
    // and moment rows can be compared independently of the model's units.
    const Mat6 G = AW * A.transpose();
    logging::error(G.allFinite(), "COUPLING: invalid distributing Gram matrix");

    Vec6 scale = Vec6::Ones();
    for (Index c = 0; c < 6; ++c) {
        if (G(c, c) > Precision(0)) scale(c) = Precision(1) / std::sqrt(G(c, c));
    }

    const Mat6 scaled = scale.asDiagonal() * G * scale.asDiagonal();
    const Eigen::SelfAdjointEigenSolver<Mat6> solver(scaled);
    logging::error(solver.info() == Eigen::Success,
        "COUPLING: distributing Gram eigensolver failed");

    const Precision tol = Precision(100) * std::numeric_limits<Precision>::epsilon();
    const Precision cutoff = tol * solver.eigenvalues().cwiseAbs().maxCoeff();
    Mat6 inverse = Mat6::Zero();
    Mat6 projector = Mat6::Zero();
    for (Index i = 0; i < 6; ++i) {
        const Precision eigenvalue = solver.eigenvalues()(i);
        if (eigenvalue <= cutoff) continue;
        const Vec6 v = solver.eigenvectors().col(i);
        inverse.noalias() += (v * v.transpose()) / eigenvalue;
        projector.noalias() += v * v.transpose();
    }

    // A reduced-rank cloud may still support some individual master DOFs.
    // Do not silently constrain an unsupported translation or rotation.
    for (Index c = 0; c < 6; ++c) {
        if (!coupled_dofs(c)) continue;
        logging::error((projector.col(c) - Vec6::Unit(c)).norm() <= std::sqrt(tol),
            "COUPLING: master DOF ", c + 1, " of node ", master_node,
            " is not controlled by the slave translations");
    }

    const DynamicMatrix B = scale.asDiagonal() * inverse * scale.asDiagonal() * AW;
    logging::error(B.allFinite(),
        "COUPLING: distributing coupling coefficients are not finite");

    // q_m(c) - sum_k B(c, k) u_k = 0 for every coupled master DOF c
    for (Index c = 0; c < 6; ++c) {
        if (!coupled_dofs(c)) continue;

        Equation equation {};
        equation.entries.push_back(EquationEntry {master_node, c, Precision(1)});
        for (Index k = 0; k < n; ++k) {
            for (Index d = 0; d < 3; ++d) {
                const Precision coeff = B(c, 3 * k + d);
                if (coeff == Precision(0)) continue;
                equation.entries.push_back(EquationEntry {ids[k], d, -coeff});
            }
        }

        logging::error(equation.entries.size() > 1,
            "COUPLING: master DOF ", c + 1, " of node ", master_node, " is not controlled by the slave translations");
        equations.push_back(std::move(equation));
    }

    return equations;
}


/**
 * @brief Computes the necessary DOFs for the master node based on the coupling.
 *
 * This method checks which degrees of freedom (DOFs) need to be active for the
 * master node based on the coupling configuration and the active DOFs in the slave nodes.
 *
 * @param system_dofs Current DOF activation of all nodes, not yet numbered.
 * @return Dofs A Dofs object indicating which DOFs are required for the master node.
 */
Dofs Coupling::master_dofs(const model::SystemDofs& system_dofs, model::ModelData& model_data) {
    // A distributing coupling drives exactly the coupled master DOFs
    if (type == CouplingType::STRUCTURAL) {
        return coupled_dofs;
    }

    Dofs                     slave_dofs = {false, false, false, false, false, false};
    const std::vector<Index> ids        = slave_node_ids(model_data);

    // Determine which DOFs are active for the slave nodes
    for (Index slave_node : ids) {
        for (Index i = 0; i < 6; i++) {
            slave_dofs(i) |= system_dofs.active(slave_node, i);
        }
    }

    // Determine necessary master DOFs based on coupling and slave DOFs
    bool x_translation_needed = coupled_dofs(0) && slave_dofs(0);
    bool y_translation_needed = coupled_dofs(1) && slave_dofs(1);
    bool z_translation_needed = coupled_dofs(2) && slave_dofs(2);

    bool x_rotation_needed    = (coupled_dofs(3) && slave_dofs(3)) || (slave_dofs(1) || slave_dofs(2));
    bool y_rotation_needed    = (coupled_dofs(4) && slave_dofs(4)) || (slave_dofs(0) || slave_dofs(2));
    bool z_rotation_needed    = (coupled_dofs(5) && slave_dofs(5)) || (slave_dofs(0) || slave_dofs(1));

    return Dofs {x_translation_needed,
                 y_translation_needed,
                 z_translation_needed,
                 x_rotation_needed,
                 y_rotation_needed,
                 z_rotation_needed};
}

static inline std::string dofs_to_string(const Dofs& m) {
    // Order: Ux, Uy, Uz, Rx, Ry, Rz
    static const char* labels[6] = {"Ux","Uy","Uz","Rx","Ry","Rz"};
    std::ostringstream oss;
    bool first = true;
    for (Index i = 0; i < 6; ++i) {
        if (m(i)) {
            if (!first) oss << ", ";
            oss << labels[i];
            first = false;
        }
    }
    if (first) oss << "(none)";
    return oss.str();
}

std::string Coupling::str() const {
    std::ostringstream s;
    // Type
    s << (type == CouplingType::KINEMATIC ? "Kinematic" : "Structural") << ": ";
    // Master
    if (master_region) {
        s << "master=" << master_region->name << " (node " << master_node << ")";
    } else {
        s << "master=node " << master_node;
    }
    // Slave
    s << ", slave=";
    if (!slave_nodes && !slave_surfaces) throw std::runtime_error("Coupling::str(): neither slave_nodes nor slave_surfaces set");
    if (slave_nodes)    s << "NSET "  << slave_nodes->name;
    if (slave_surfaces) s << "SFSET " << slave_surfaces->name;
    // DOFs
    s << ", dofs=[" << dofs_to_string(coupled_dofs) << "]";
    return s.str();
}
}    // namespace constraint
}    // namespace fem
