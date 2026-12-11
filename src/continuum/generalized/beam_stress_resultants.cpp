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

// Stores the six resultants in the order defined by Component.
BeamStressResultants::BeamStressResultants(const Vec6& values)
    : values_(values) {}

// Assembles the resultants from section force and section moment.
//
// Both are integrals of the traction t = S d_1 over the cross-section A,
//
//     n = int_A t dA,    m = int_A r x t dA,
//
// with the position r of a section point relative to the moment reference.
BeamStressResultants::BeamStressResultants(const Vec3& forces,
                                           const Vec3& moments) {
    // n occupies the first three entries, m the last three
    values_.template head<3>() = forces;
    values_.template tail<3>() = moments;
}

// Maps a named component onto the underlying vector.
Precision& BeamStressResultants::operator[](Component component) {
    return values_(static_cast<Index>(component));
}

Precision BeamStressResultants::operator[](Component component) const {
    return values_(static_cast<Index>(component));
}

// Section force n = [N, V_2, V_3].
//
// N acts along the beam axis d_1, V_2 and V_3 are the shear forces along the
// section axes. The force does not depend on the moment reference point.
Vec3 BeamStressResultants::forces() const {
    return values_.template head<3>();
}

// Section moment m = [T, M_2, M_3].
//
// T is the torque about the beam axis, M_2 and M_3 the bending moments about
// the section axes, all taken about the current moment reference point.
Vec3 BeamStressResultants::moments() const {
    return values_.template tail<3>();
}

// Moves the moment reference point of the resultants.
//
// Let the current moments be taken about point P and the new reference be Q,
// with lever = r_P - r_Q. The same force n then produces the additional moment
// lever x n about Q:
//
//     m_Q = int (r - r_Q) x t dA = int (r - r_P) x t dA + (r_P - r_Q) x int t dA
//         = m_P + lever x n.
//
// The force itself is unchanged. B31 uses this to report resultants evaluated
// at the shear point about the section reference point.
BeamStressResultants BeamStressResultants::shifted(const Vec3& lever) const {
    const Vec3 force = forces();

    // Add the moment of the unchanged force about the new reference point
    return BeamStressResultants(force, Vec3(moments() + lever.cross(force)));
}

// Exposes the complete state for element assembly with B^T.
const Vec6& BeamStressResultants::values() const {
    return values_;
}

Vec6& BeamStressResultants::values() {
    return values_;
}

} // namespace fem
