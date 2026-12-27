/**
 * @file nonlinear_state_manager.h
 * @brief Defines the coordination of nonlinear contact trial states.
 *
 * The nonlinear state manager coordinates the transactional augmented-Lagrange
 * state maintained by surface-to-surface contact. Contact geometry is always
 * reconstructed from current nodal positions and is never stored between
 * evaluations.
 *
 * Contact multiplier trials follow the nested predictor, line-search and
 * augmentation transactions of the nonlinear controller. Contact penalty
 * adaptation is preserved across resumed steps and reset by independent load
 * cases. Displacements and material history belong to model::State.
 *
 * @see constraint::Contact
 * @see model::State
 * @see tools::LoadControl
 * @see tools::ArcLengthControl
 *
 * @author Finn Eggers
 * @date 10.08.2026
 */

#pragma once

namespace fem {
namespace model {
struct Model;
}

namespace loadcase {
namespace tools {

/**
 * @brief Coordinates the contact trial state with the nonlinear path controller.
 *
 * Surface contact retains its own nested augmented-Lagrange state. This manager
 * only synchronizes contact begin/commit/rollback operations with the path
 * controller and triggers the post-Newton penalty/multiplier update. No contact
 * geometry or master-facet ownership is stored here.
 */
class NonlinearStateManager {
public:
    explicit NonlinearStateManager(model::Model& model);
    ~NonlinearStateManager() = default;

    NonlinearStateManager(const NonlinearStateManager&)            = delete;
    NonlinearStateManager& operator=(const NonlinearStateManager&) = delete;

    // Nested contact multiplier/evaluation transactions
    void begin_contact_trial();
    void commit_contact_trial();
    void rollback_contact_trial();

    // Post-Newton augmented-Lagrange multiplier and penalty update
    bool update_contact_active_set();

private:
    // Model whose nonlinear state is coordinated
    model::Model& model_;
};

} // namespace tools
} // namespace loadcase
} // namespace fem
