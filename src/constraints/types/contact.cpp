/**
 * @file contact.cpp
 * @brief Implements the common base of frictionless penalty contact.
 *
 * @see contact.h
 *
 * @author Finn Eggers
 * @date 03.12.2026
 */

#include "contact.h"

#include "../../core/logging.h"

#include <cmath>
#include <utility>

namespace fem::constraint {

Contact::Contact(model::SurfaceRegion::Ptr master,
                 Precision                 max_distance,
                 Precision                 penalty_stiffness,
                 Precision                 contact_clearance,
                 bool                      flip_master_normal)
    : master_surfaces(std::move(master)),
      search_distance(max_distance),
      penalty        (penalty_stiffness),
      clearance      (contact_clearance),
      flip_normal    (flip_master_normal) {
    logging::error(master_surfaces != nullptr && master_surfaces->size() > 0,
        "CONTACT: master surface region is empty or undefined");
    logging::error(std::isfinite(penalty) && penalty > Precision(0),
        "CONTACT: PENALTY must be finite and positive");
    logging::error(search_distance > Precision(0),
        "CONTACT: DISTANCE must be positive");
    logging::error(std::isfinite(clearance),
        "CONTACT: CLEARANCE must be finite");
}

void Contact::scatter(const std::vector<Index>& nodes,
                      const DynamicVector&      force,
                      const DynamicMatrix&      tangent,
                      model::SystemDofs&        system_nodal_dofs,
                      model::NodeData&          nodal_forces,
                      TripletList&              triplets) {
    const Index n_dofs = 3 * static_cast<Index>(nodes.size());

    std::vector<Index> global_dofs(n_dofs);
    for (Index i = 0; i < n_dofs; ++i) {
        nodal_forces(nodes[i / 3], i % 3) += force(i);
        global_dofs[i] = system_nodal_dofs(nodes[i / 3], i % 3);
    }

    // Inactive DOFs and roundoff entries of outer products are skipped
    for (Index row = 0; row < n_dofs; ++row) {
        if (global_dofs[row] < 0) continue;
        for (Index col = 0; col < n_dofs; ++col) {
            if (global_dofs[col] < 0 || std::abs(tangent(row, col)) <= Precision(1e-14)) continue;
            triplets.emplace_back(global_dofs[row], global_dofs[col], tangent(row, col));
        }
    }
}

} // namespace fem::constraint
