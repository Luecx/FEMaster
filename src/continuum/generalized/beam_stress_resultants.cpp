/**
 * @file beam_stress_resultants.cpp
 * @brief Implements storage, block access and reference-point shifts of beam resultants.
 *
 * @see beam_stress_resultants.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#include "beam_stress_resultants.h"

#include <Eigen/Geometry>

namespace fem {

// Starts from zero resultants.
BeamStressResultants::BeamStressResultants()
    : Quantity(Vec6::Zero()) {}

// Stores the six resultants in the order defined by Component.
BeamStressResultants::BeamStressResultants(const Vec6& values)
    : Quantity(values) {}

/**
 * @brief Assembles the resultants from section force and section moment.
 *
 * Both are integrals of the traction t = S d_1 over the cross-section A,
 *
 *     n = int_A t dA,    m = int_A r x t dA,
 *
 * with the position r of a section point relative to the moment reference.
 *
 * @param forces Section force n = [N, V_2, V_3].
 * @param moments Section moment m = [T, M_2, M_3].
 */
BeamStressResultants::BeamStressResultants(const Vec3& forces,
                                           const Vec3& moments) {
    // n occupies the first three entries, m the last three
    value.template head<3>() = forces;
    value.template tail<3>() = moments;
}

// Maps a named component onto the underlying vector.
Precision& BeamStressResultants::operator[](Component component) {
    return value(static_cast<Index>(component));
}

Precision BeamStressResultants::operator[](Component component) const {
    return value(static_cast<Index>(component));
}

/**
 * @brief Section force n = [N, V_2, V_3].
 *
 * N acts along the beam axis d_1, V_2 and V_3 are the shear forces along the
 * section axes. The force does not depend on the moment reference point.
 *
 * @return Section force n in the section frame.
 */
Vec3 BeamStressResultants::forces() const {
    return value.template head<3>();
}

/**
 * @brief Section moment m = [T, M_2, M_3].
 *
 * T is the torque about the beam axis, M_2 and M_3 the bending moments about
 * the section axes, all taken about the current moment reference point.
 *
 * @return Section moment m about the current reference point.
 */
Vec3 BeamStressResultants::moments() const {
    return value.template tail<3>();
}

/**
 * @brief Moves the moment reference point of the resultants.
 *
 * Let the current moments be taken about point P and the new reference be Q,
 * with lever = r_P - r_Q. The same force n then produces the additional moment
 * lever x n about Q:
 *
 *     m_Q = int (r - r_Q) x t dA = int (r - r_P) x t dA + (r_P - r_Q) x int t dA
 *         = m_P + lever x n.
 *
 * The force itself is unchanged. GEBT uses this to report resultants evaluated
 * at the shear point about the section reference point.
 *
 * @param lever Position of the current moment reference point relative to the new one, r_P - r_Q, in the section frame.
 * @return Resultants with moments taken about the new reference point.
 */
BeamStressResultants BeamStressResultants::shifted(const Vec3& lever) const {
    const Vec3 force = forces();

    // Add the moment of the unchanged force about the new reference point
    return BeamStressResultants(force, Vec3(moments() + lever.cross(force)));
}

// Exposes the complete state for element assembly with B^T.
const Vec6& BeamStressResultants::values() const {
    return value;
}

Vec6& BeamStressResultants::values() {
    return value;
}

} // namespace fem
