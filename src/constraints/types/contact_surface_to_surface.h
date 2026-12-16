/**
 * @file contact_surface_to_surface.h
 * @brief Declares frictionless segment-based mortar penalty contact.
 *
 * Every slave facet is split into node triangles. On each slave triangle the
 * nodal gap is weighted with the linear hat functions of its three nodes and
 * integrated over the overlap with all facing master triangles:
 *
 *     g_i = int W_i g dA / int W_i dA,     W_i >= 0.
 *
 * The weights are nonnegative, so a negative nodal gap always represents a net
 * penetration of the support of node i. The penalty law p_i = eps max(0, -g_i)
 * gives a pressure; PENALTY therefore has the unit force / length^3.
 *
 * @see contact.h
 *
 * @author Finn Eggers
 * @date 03.12.2026
 */

#pragma once

#include "contact.h"

namespace fem::constraint {

class SurfaceToSurfaceContact : public Contact {
    // Model::compile() remaps part-local copies into assembly space
    friend struct model::Model;

    model::SurfaceRegion::Ptr slave_surfaces;

public:
    SurfaceToSurfaceContact(model::SurfaceRegion::Ptr master,
                            model::SurfaceRegion::Ptr slave,
                            Precision                 max_distance,
                            Precision                 penalty_stiffness,
                            Precision                 contact_clearance,
                            bool                      flip_master_normal);

    // Penalty residual and frozen-geometry tangent in the current configuration
    void assemble(model::SystemDofs& system_nodal_dofs,
                  model::ModelData&  model_data,
                  model::NodeData&   nodal_forces,
                  TripletList&       triplets) const;
};

} // namespace fem::constraint
