/**
 * @file contact_node_to_surface.h
 * @brief Declares frictionless node-to-surface penalty contact.
 *
 * Every slave node is projected normally onto the closest master facet within
 * DISTANCE. With the current master normal n and the gap
 *
 *     g = (x_s - x_m) . n - clearance,
 *
 * the penalty energy 1/2 eps <-g>^2 gives a nodal force; PENALTY therefore has
 * the unit force / length. The tangent includes the linearization of the
 * closest point and of the master normal.
 *
 * @see contact.h
 *
 * @author Finn Eggers
 * @date 03.12.2026
 */

#pragma once

#include "contact.h"

namespace fem {
namespace model {
template<Index N>
struct Surface;
}

namespace constraint {

class NodeToSurfaceContact : public Contact {
    // Model::compile() remaps part-local copies into assembly space
    friend struct model::Model;

    model::NodeRegion::Ptr slave_nodes;

    // Local residual and consistent tangent of one slave node and its master facet
    template<Index N>
    void assemble_pair(const model::Surface<N>& surface,
                       Index                    slave_node,
                       const Vec2&              local,
                       const model::Field&      node_coords,
                       model::SystemDofs&       system_nodal_dofs,
                       model::NodeData&         nodal_forces,
                       TripletList&             triplets) const;

public:
    NodeToSurfaceContact(model::SurfaceRegion::Ptr master,
                         model::NodeRegion::Ptr    slave,
                         Precision                 max_distance,
                         Precision                 penalty_stiffness,
                         Precision                 contact_clearance,
                         bool                      flip_master_normal);

    // Penalty residual and consistent tangent in the current configuration
    void assemble(model::SystemDofs& system_nodal_dofs,
                  model::ModelData&  model_data,
                  model::NodeData&   nodal_forces,
                  TripletList&       triplets) const;
};

} // namespace constraint
} // namespace fem
