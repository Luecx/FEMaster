/**
 * @file beam_generalized_strain.inl
 * @brief Implements storage and block access of the beam section strain.
 *
 * @see beam_generalized_strain.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#pragma once

namespace fem::continuum {

// Starts from the undeformed state with zero strain and zero derivatives.
template<int N, int Order>
BeamGeneralizedStrain<N, Order>::BeamGeneralizedStrain()
    : Base(Vec6::Zero()) {}

// Stores the six section strains in the order defined by Component.
template<int N, int Order>
BeamGeneralizedStrain<N, Order>::BeamGeneralizedStrain(const Vec6& values)
    : Base(values) {}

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
template<int N, int Order>
BeamGeneralizedStrain<N, Order>::BeamGeneralizedStrain(const Vec3& translational,
                                                       const Vec3& rotational)
    : Base(Vec6::Zero()) {
    // Gamma occupies the first three entries, K the last three
    this->value.template head<3>() = translational;
    this->value.template tail<3>() = rotational;
}

// Maps a named component onto the underlying vector.
template<int N, int Order>
Precision& BeamGeneralizedStrain<N, Order>::operator[](Component component) requires(Order == 0) {
    return this->value(static_cast<Index>(component));
}

template<int N, int Order>
Precision BeamGeneralizedStrain<N, Order>::operator[](Component component) const {
    return this->value(static_cast<Index>(component));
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
template<int N, int Order>
Vec3 BeamGeneralizedStrain<N, Order>::translational() const {
    return this->value.template head<3>();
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
template<int N, int Order>
Vec3 BeamGeneralizedStrain<N, Order>::rotational() const {
    return this->value.template tail<3>();
}

// Exposes the complete state for element assembly with B^T and section tangents.
template<int N, int Order>
const Vec6& BeamGeneralizedStrain<N, Order>::values() const {
    return this->value;
}

template<int N, int Order>
Vec6& BeamGeneralizedStrain<N, Order>::values() requires(Order == 0) {
    return this->value;
}

} // namespace fem::continuum
