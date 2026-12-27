/**
 * @file nonlinear_state_manager.cpp
 * @brief Implements the coordination of nonlinear contact trial states.
 *
 * Surface-to-surface contact owns its augmented-Lagrange multiplier history and
 * nested trial stack internally. This manager only coordinates begin, commit and
 * rollback operations with the nonlinear path controller. Contact geometry is
 * reconstructed from current nodal positions on every assembly. Adapted
 * contact penalties persist across resumed steps and reset on independent ones.
 *
 * @see NonlinearStateManager
 * @see constraint::Contact
 * @see LoadControl
 * @see ArcLengthControl
 *
 * @author Finn Eggers
 * @date 10.08.2026
 */

#include "nonlinear_state_manager.h"

#include "../../core/logging.h"
#include "../../model/model.h"

namespace fem {
namespace loadcase {
namespace tools {

/**
 * Creates the contact state coordinator for one load-case execution.
 *
 * @param model Model whose contact state is coordinated.
 */
NonlinearStateManager::NonlinearStateManager(model::Model& model)
    : model_(model) {}

/**
 * Opens one nested transactional contact trial.
 *
 * Surface mortar has no discrete partner state to freeze or refresh. Predictor,
 * line-search, increment and post-Newton transactions therefore share the same
 * begin operation and differ only in how the nonlinear controller commits or
 * rolls them back.
 */
void NonlinearStateManager::begin_contact_trial() {
    for (const auto& contact : model_._data->contacts) {
        contact.begin_trial();
    }
}

/**
 * Commits the innermost contact trial into its parent transaction or committed
 * contact history. Geometry is not involved because it is never stored.
 */
void NonlinearStateManager::commit_contact_trial() {
    for (const auto& contact : model_._data->contacts) {
        contact.commit_trial();
    }
}

/**
 * Discards the innermost contact trial and restores the parent multiplier and
 * accepted evaluation state. Current geometry requires no explicit restoration.
 */
void NonlinearStateManager::rollback_contact_trial() {
    for (const auto& contact : model_._data->contacts) {
        contact.rollback_trial();
    }
}

/**
 * Updates contact after a converged inner Newton solve.
 *
 * Penalty adaptation is evaluated first from the penetration reached after the
 * previous multiplier augmentation. If penetration did not decrease by at least
 * 20 %, the effective penalty is increased by one decade. The following
 * multiplier update then uses this adapted penalty. The effective penalty was
 * reset only when this manager was constructed and therefore persists across
 * accepted increments.
 *
 * The path controller interprets `false` as a request to repeat Newton at the
 * same load factor with the updated contact history.
 *
 * @return `true` when no contact multiplier changed; `false` when at least one
 *         contact requires another Newton equilibrium solve.
 */
bool NonlinearStateManager::update_contact_active_set() {
    bool changed = false;

    for (const auto& contact : model_._data->contacts) {
        if (contact.adapt_penalty()) {
            logging::info(true,
                "CONTACT: penetration stagnated; increasing effective penalty to ",
                contact.current_penalty());
        }

        const bool contact_changed = contact.update_augmented_lagrange();
        contact.finish_augmentation(contact_changed);
        changed = contact_changed || changed;
    }

    return !changed;
}

} // namespace tools
} // namespace loadcase
} // namespace fem
