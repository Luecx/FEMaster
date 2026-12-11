/**
 * @file beam_generalized_strain.cpp
 * @brief Implements storage and block access of the beam section strain.
 *
 * @see beam_generalized_strain.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#include "beam_generalized_strain.h"

namespace fem {

// Stores the six section strains in the order defined by Component.
BeamGeneralizedStrain::BeamGeneralizedStrain(const Vec6& values)
    : values_(values) {}

/**
 * @brief Assembles the section strain from its two kinematic blocks.
 *
 * The translational strain Gamma = D^T x' - e_1 measures stretching and shear
 * of the centerline relative to the cross-section frame; the rotational strain
 * K = axial(D^T D') measures how fast the frame rotates along the beam axis.
 *
 * @param translational Translational strain Gamma = [epsilon, gamma_2, gamma_3].
 * @param rotational Rotational strain K = [kappa_1, kappa_2, kappa_3].
 */
BeamGeneralizedStrain::BeamGeneralizedStrain(const Vec3& translational,
                                             const Vec3& rotational) {
    // Gamma occupies the first three entries, K the last three
    values_.template head<3>() = translational;
    values_.template tail<3>() = rotational;
}

// Maps a named component onto the underlying vector.
Precision& BeamGeneralizedStrain::operator[](Component component) {
    return values_(static_cast<Index>(component));
}

Precision BeamGeneralizedStrain::operator[](Component component) const {
    return values_(static_cast<Index>(component));
}

/**
 * @brief Translational strain Gamma = [epsilon, gamma_2, gamma_3].
 *
 * For a straight, unsheared beam the centerline tangent x' coincides with the
 * first director d_1, so Gamma = 0. epsilon = d_1 . x' - 1 is the axial
 * stretch minus one, gamma_a = d_a . x' the shear angle in plane 1-a.
 *
 * @return Translational strain Gamma in the section frame.
 */
Vec3 BeamGeneralizedStrain::translational() const {
    return values_.template head<3>();
}

/**
 * @brief Rotational strain K = [kappa_1, kappa_2, kappa_3].
 *
 * K is the axial vector of the skew tensor D^T D', i.e. the rotation rate of
 * the section frame per unit arc length expressed in the section frame:
 * kappa_1 is the twist rate about the beam axis, kappa_2 and kappa_3 are the
 * bending curvatures about the section axes.
 *
 * @return Rotational strain K in the section frame.
 */
Vec3 BeamGeneralizedStrain::rotational() const {
    return values_.template tail<3>();
}

// Exposes the complete state for element assembly with B^T and section tangents.
const Vec6& BeamGeneralizedStrain::values() const {
    return values_;
}

Vec6& BeamGeneralizedStrain::values() {
    return values_;
}

} // namespace fem
