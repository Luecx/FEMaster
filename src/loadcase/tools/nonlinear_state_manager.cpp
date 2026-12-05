/**
 * @file nonlinear_state_manager.cpp
 * @brief Implements nonlinear material state management.
 *
 * Material history is represented by committed input and trial output fields.
 * Every constitutive evaluation reads only the committed material history and
 * may overwrite the trial field without modifying the last accepted state.
 *
 * @see NonlinearStateManager
 * @see LoadControl
 * @see ArcLengthControl
 *
 * @author Finn Eggers
 * @date 10.08.2026
 */

#include "nonlinear_state_manager.h"

#include "../../core/logging.h"
#include "../../model/model.h"

#include <utility>

namespace fem {
namespace loadcase {
namespace tools {

/**
 * Creates the nonlinear state coordinator for one load-case execution.
 *
 * Material history is allocated by Model::step_begin() before element caches
 * are built. This manager coordinates trial and committed state transitions,
 * without resetting history when a new nonlinear analysis starts.
 *
 * @param model Model whose material state is coordinated.
 */
NonlinearStateManager::NonlinearStateManager(model::Model& model)
    : model_(model) {
    material_state_size_ = model_.maximum_material_state_size();
    if (material_state_size_ == 0) {
        return;
    }

    // Reuse the two fields initialized before element step caches are built.
    logging::error(model_._data->material_state_old != nullptr,
        "Nonlinear material input state is not initialized");
    logging::error(model_._data->material_state_new != nullptr,
        "Nonlinear material output state is not initialized");
    logging::error(model_._data->material_state_old != model_._data->material_state_new,
        "Nonlinear material input and output states must use separate storage");

    reset_material_state();
}

/**
 * Restarts the active constitutive trial from the last committed material state.
 *
 * Independent Newton, predictor and line-search evaluations write a fresh trial
 * field while continuing to read the committed state. Copying the committed
 * values also preserves unused components and deterministic trial contents.
 */
void NonlinearStateManager::reset_material_state() {
    if (material_state_size_ == 0) {
        return;
    }

    model_._data->material_state_new->values = model_._data->material_state_old->values;
    name_material_states();
}

/**
 * Accepts the current material trial as the new constitutive history.
 *
 * The committed and trial field objects are swapped instead of copying the
 * accepted data twice. The new trial buffer is then initialized from the accepted
 * state so the next independent evaluation starts from identical history.
 */
void NonlinearStateManager::commit_material_state() {
    if (material_state_size_ == 0) {
        return;
    }

    std::swap(model_._data->material_state_old, model_._data->material_state_new);
    model_._data->material_state_new->values = model_._data->material_state_old->values;
    name_material_states();
}

/**
 * Restores the semantic names of the committed input and trial output fields
 * after their pointers have been swapped by a material-state commit.
 */
void NonlinearStateManager::name_material_states() {
    model_._data->material_state_old->name = "MATERIAL_STATE_OLD";
    model_._data->material_state_new->name = "MATERIAL_STATE_NEW";
}

} // namespace tools
} // namespace loadcase
} // namespace fem
