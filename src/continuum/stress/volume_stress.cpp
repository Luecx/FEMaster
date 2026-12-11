/**
 * @file volume_stress.cpp
 * @brief Implements tensor storage, Voigt views and basis changes of volume stress.
 *
 * The tensor is the only stored representation. The physical-shear Voigt
 * vector is assembled on demand from the upper triangle, and basis changes
 * rotate the tensor directly, which keeps them valid for non-symmetric
 * measures as well.
 *
 * @see volume_stress.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#include "volume_stress.h"

namespace fem {

/**
 * @brief Constructs the symmetric tensor from a physical-shear Voigt vector.
 *
 * Shear stresses are tensor components, so they are written unscaled into
 * both symmetric off-diagonal entries.
 *
 * @param voigt Stress components ordered as [xx, yy, zz, yz, xz, xy].
 */
VolumeStress::VolumeStress(const Vec6& voigt) {
    tensor_ << voigt(0), voigt(5), voigt(4),
               voigt(5), voigt(1), voigt(3),
               voigt(4), voigt(3), voigt(2);
}

// Store the supplied tensor; symmetric measures symmetrize in their own constructors
VolumeStress::VolumeStress(const Mat3& tensor)
    : tensor_(tensor) {}

/**
 * @brief Returns a named Voigt component.
 *
 * Shear components are read from the upper triangle. For symmetric measures
 * both triangles agree; non-symmetric measures hide this accessor.
 *
 * @param component Named Voigt component.
 * @return Physical stress component.
 */
Precision VolumeStress::operator[](Component component) const {
    switch (component) {
        case Component::XX: return tensor_(0, 0);
        case Component::YY: return tensor_(1, 1);
        case Component::ZZ: return tensor_(2, 2);
        case Component::YZ: return tensor_(1, 2);
        case Component::XZ: return tensor_(0, 2);
        case Component::XY: return tensor_(0, 1);
    }
    return Precision(0);
}

/**
 * @brief Writes a named Voigt component.
 *
 * Shear components are written into both symmetric entries, so the tensor
 * stays symmetric under component-wise construction.
 *
 * @param component Named Voigt component.
 * @param value Physical stress component.
 */
void VolumeStress::set(Component component, Precision value) {
    switch (component) {
        case Component::XX: tensor_(0, 0) = value;                        break;
        case Component::YY: tensor_(1, 1) = value;                        break;
        case Component::ZZ: tensor_(2, 2) = value;                        break;
        case Component::YZ: tensor_(1, 2) = value; tensor_(2, 1) = value; break;
        case Component::XZ: tensor_(0, 2) = value; tensor_(2, 0) = value; break;
        case Component::XY: tensor_(0, 1) = value; tensor_(1, 0) = value; break;
    }
}

// Expose the stored tensor for tensor algebra in materials and elements
const Mat3& VolumeStress::tensor() const {
    return tensor_;
}

// Assemble the physical-shear Voigt vector from the upper triangle
const Vec6 VolumeStress::voigt() const {
    Vec6 voigt;
    voigt << tensor_(0, 0),
             tensor_(1, 1),
             tensor_(2, 2),
             tensor_(1, 2),
             tensor_(0, 2),
             tensor_(0, 1);
    return voigt;
}

/**
 * @brief Expresses the stress tensor in another orthonormal basis.
 *
 *     T_to = R T_from R^T,    R = Q_to^T Q_from
 *
 * The rotation acts on the full tensor, so it applies unchanged to symmetric
 * and non-symmetric measures.
 *
 * @param from_basis Orthonormal source basis expressed in global coordinates.
 * @param to_basis Orthonormal target basis expressed in global coordinates.
 * @return Stress tensor components in the target basis.
 */
VolumeStress VolumeStress::transformed(const cos::Basis& from_basis,
                                       const cos::Basis& to_basis) const {
    // Resolve source basis vectors in the target basis
    const Mat3 R = to_basis.transpose() * from_basis;

    return VolumeStress(Mat3(R * tensor_ * R.transpose()));
}

// Build the Voigt transformation for physical shear stresses
Mat6 VolumeStress::get_transformation_matrix(const cos::Basis& from_basis,
                                             const cos::Basis& to_basis) {
    const Mat3 R = to_basis.transpose() * from_basis;

    const Precision R11 = R(0, 0);
    const Precision R12 = R(0, 1);
    const Precision R13 = R(0, 2);
    const Precision R21 = R(1, 0);
    const Precision R22 = R(1, 1);
    const Precision R23 = R(1, 2);
    const Precision R31 = R(2, 0);
    const Precision R32 = R(2, 1);
    const Precision R33 = R(2, 2);

    Mat6 transformation;
    transformation <<
        R11 * R11, R12 * R12, R13 * R13, Precision(2) * R12 * R13, Precision(2) * R11 * R13, Precision(2) * R11 * R12,
        R21 * R21, R22 * R22, R23 * R23, Precision(2) * R22 * R23, Precision(2) * R21 * R23, Precision(2) * R21 * R22,
        R31 * R31, R32 * R32, R33 * R33, Precision(2) * R32 * R33, Precision(2) * R31 * R33, Precision(2) * R31 * R32,
        R21 * R31, R22 * R32, R23 * R33, R22 * R33 + R23 * R32, R21 * R33 + R23 * R31, R21 * R32 + R22 * R31,
        R11 * R31, R12 * R32, R13 * R33, R12 * R33 + R13 * R32, R11 * R33 + R13 * R31, R11 * R32 + R12 * R31,
        R11 * R21, R12 * R22, R13 * R23, R12 * R23 + R13 * R22, R11 * R23 + R13 * R21, R11 * R22 + R12 * R21;
    return transformation;
}

} // namespace fem
