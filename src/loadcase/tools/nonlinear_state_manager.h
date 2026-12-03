/**
 * @file nonlinear_state_manager.h
 * @brief Defines nonlinear material state management.
 *
 * The nonlinear state manager coordinates the committed and trial material-point
 * history buffers stored by `ModelData`. Material history is committed per
 * accepted physical increment.
 *
 * @see model::ModelData::material_state_old
 * @see model::ModelData::material_state_new
 * @see tools::LoadControl
 * @see tools::ArcLengthControl
 *
 * @author Finn Eggers
 * @date 10.08.2026
 */

#pragma once

#include "../../data/field.h"

namespace fem {
namespace model {
struct Model;
}

namespace loadcase {
namespace tools {

/**
 * @brief Coordinates nonlinear material history.
 *
 * Material evaluations read the committed field and write a separate trial
 * field. Independent residual and tangent evaluations therefore cannot advance
 * their own input history. Accepted increments promote the trial constitutive
 * state to the committed field.
 */
class NonlinearStateManager {
public:
    explicit NonlinearStateManager(model::Model& model);
    ~NonlinearStateManager() = default;

    NonlinearStateManager(const NonlinearStateManager&)            = delete;
    NonlinearStateManager& operator=(const NonlinearStateManager&) = delete;

    // Material history used by constitutive evaluations
    void reset_material_state();
    void commit_material_state();

private:
    // Restore semantic field names after committed/trial pointer swaps
    void name_material_states();

    // Model whose nonlinear state is coordinated
    model::Model& model_;

    // Uniform constitutive history width; zero denotes stateless materials
    Index material_state_size_ = 0;
};

} // namespace tools
} // namespace loadcase
} // namespace fem
