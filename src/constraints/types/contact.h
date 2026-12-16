/**
 * @file contact.h
 * @brief Declares the common base of frictionless penalty contact.
 *
 * A contact pair consists of a master surface region and a slave region. The
 * slave region and the gap discretization are defined by the derived types:
 *
 *  - `SurfaceToSurfaceContact`: segment-based mortar penalty contact,
 *  - `NodeToSurfaceContact`   : closest-point penalty contact of slave nodes.
 *
 * Both formulations are pure penalty methods without persistent contact state.
 * Gaps, partners and overlaps are recomputed from the current nodal positions
 * on every assembly.
 *
 * @see contact_surface_to_surface.h
 * @see contact_node_to_surface.h
 *
 * @author Finn Eggers
 * @date 03.12.2026
 */

#pragma once

#include "../../core/types_eig.h"
#include "../../data/field.h"
#include "../../data/region.h"
#include "../../model/system_dofs.h"

#include <limits>
#include <vector>

namespace fem {
namespace model {
struct Model;
struct ModelData;
}

namespace constraint {

// Shared input parameters and global scattering of penalty contact pairs.
class Contact {
    // Model::compile() remaps part-local copies into assembly space
    friend struct model::Model;

protected:
    // Gaps at or below this value contribute stiffness. Exactly touching pairs
    // therefore already support the first predictor without carrying force.
    static constexpr Precision closed_gap_tolerance = Precision(1e-10);

    model::SurfaceRegion::Ptr master_surfaces;
    Precision                 search_distance;
    Precision                 penalty;
    Precision                 clearance;
    bool                      flip_normal;

    Contact(model::SurfaceRegion::Ptr master,
            Precision                 max_distance,
            Precision                 penalty_stiffness,
            Precision                 contact_clearance,
            bool                      flip_master_normal);

    // Adds a local translational force vector and tangent of the given nodes
    static void scatter(const std::vector<Index>& nodes,
                        const DynamicVector&      force,
                        const DynamicMatrix&      tangent,
                        model::SystemDofs&        system_nodal_dofs,
                        model::NodeData&          nodal_forces,
                        TripletList&              triplets);
};

} // namespace constraint
} // namespace fem
