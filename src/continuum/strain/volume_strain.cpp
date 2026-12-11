/**
 * @file volume_strain.cpp
 * @brief Implements tensor storage, Voigt views and basis changes of volume strain.
 *
 * The symmetric strain tensor is the only stored representation. The
 * engineering-shear Voigt vector is assembled on demand, and component writes
 * keep both symmetric entries consistent. The same linear conversions apply to
 * total strains, increments and variations.
 *
 * @see volume_strain.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#include "volume_strain.h"

namespace fem {

/**
 * @brief Constructs the symmetric tensor from an engineering-shear Voigt vector.
 *
 * Engineering shear strains are twice the tensor components, so they are
 * halved before being written into both symmetric off-diagonal entries.
 *
 * @param voigt Strain components ordered as [xx, yy, zz, gamma_yz, gamma_xz, gamma_xy].
 */
VolumeStrain::VolumeStrain(const Vec6& voigt) {
    // Halve engineering shear strains to obtain tensor components
    const Precision half_yz = Precision(0.5) * voigt(3);
    const Precision half_xz = Precision(0.5) * voigt(4);
    const Precision half_xy = Precision(0.5) * voigt(5);

    tensor_ << voigt(0), half_xy,  half_xz,
               half_xy,  voigt(1), half_yz,
               half_xz,  half_yz,  voigt(2);
}

// Symmetrize on construction; every strain measure of the library is symmetric
VolumeStrain::VolumeStrain(const Mat3& tensor)
    : tensor_(Precision(0.5) * (tensor + tensor.transpose())) {}

/**
 * @brief Returns a named Voigt component.
 *
 * Normal components are returned unchanged; shear components are returned as
 * engineering strains, i.e. twice the tensor entry.
 *
 * @param component Named Voigt component.
 * @return Normal strain or engineering shear strain.
 */
Precision VolumeStrain::operator[](Component component) const {
    switch (component) {
        case Component::XX:      return tensor_(0, 0);
        case Component::YY:      return tensor_(1, 1);
        case Component::ZZ:      return tensor_(2, 2);
        case Component::GammaYZ: return Precision(2) * tensor_(1, 2);
        case Component::GammaXZ: return Precision(2) * tensor_(0, 2);
        case Component::GammaXY: return Precision(2) * tensor_(0, 1);
    }
    return Precision(0);
}

/**
 * @brief Writes a named Voigt component.
 *
 * Shear components are supplied as engineering strains and written halved into
 * both symmetric entries, so the tensor stays symmetric.
 *
 * @param component Named Voigt component.
 * @param value Normal strain or engineering shear strain.
 */
void VolumeStrain::set(Component component, Precision value) {
    const Precision half = Precision(0.5) * value;

    switch (component) {
        case Component::XX:      tensor_(0, 0) = value;                      break;
        case Component::YY:      tensor_(1, 1) = value;                      break;
        case Component::ZZ:      tensor_(2, 2) = value;                      break;
        case Component::GammaYZ: tensor_(1, 2) = half; tensor_(2, 1) = half; break;
        case Component::GammaXZ: tensor_(0, 2) = half; tensor_(2, 0) = half; break;
        case Component::GammaXY: tensor_(0, 1) = half; tensor_(1, 0) = half; break;
    }
}

// Expose the stored symmetric tensor for tensor algebra in materials
const Mat3& VolumeStrain::tensor() const {
    return tensor_;
}

// Assemble the engineering-shear Voigt vector; shear entries are doubled
const Vec6 VolumeStrain::voigt() const {
    Vec6 voigt;
    voigt << tensor_(0, 0),
             tensor_(1, 1),
             tensor_(2, 2),
             Precision(2) * tensor_(1, 2),
             Precision(2) * tensor_(0, 2),
             Precision(2) * tensor_(0, 1);
    return voigt;
}

/**
 * @brief Expresses the strain tensor in another reference basis.
 *
 *     E_to = R E_from R^T,    R = Q_to^T Q_from
 *
 * @param from_basis Orthonormal source basis expressed in global coordinates.
 * @param to_basis Orthonormal target basis expressed in global coordinates.
 * @return Transformed strain, leaving the source components unchanged.
 */
VolumeStrain VolumeStrain::transformed(const cos::Basis& from_basis,
                                       const cos::Basis& to_basis) const {
    // Resolve source basis vectors in the target basis
    const Mat3 R = to_basis.transpose() * from_basis;

    return VolumeStrain(Mat3(R * tensor_ * R.transpose()));
}

/**
 * @brief Builds the engineering-strain operator for reference-basis rotation.
 *
 * Expands E_to = R E_from R^T with R = Q_to^T Q_from into six-component
 * Voigt form. Factors of two in the shear rows account for stored engineering
 * components; no constitutive state or strain components are modified.
 *
 * @param from_basis Orthonormal source basis expressed in global coordinates.
 * @param to_basis Orthonormal target basis expressed in global coordinates.
 * @return Operator mapping source to target engineering-strain components.
 */
Mat6 VolumeStrain::get_transformation_matrix(const cos::Basis& from_basis,
                                             const cos::Basis& to_basis) {
    // Resolve source basis vectors in the target reference basis.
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

    // Expand the symmetric tensor rotation, including engineering-shear factors.
    Mat6 transformation;
    transformation <<
        R11 * R11, R12 * R12, R13 * R13, R12 * R13, R11 * R13, R11 * R12,
        R21 * R21, R22 * R22, R23 * R23, R22 * R23, R21 * R23, R21 * R22,
        R31 * R31, R32 * R32, R33 * R33, R32 * R33, R31 * R33, R31 * R32,
        Precision(2) * R21 * R31, Precision(2) * R22 * R32, Precision(2) * R23 * R33, R22 * R33 + R23 * R32, R21 * R33 + R23 * R31, R21 * R32 + R22 * R31,
        Precision(2) * R11 * R31, Precision(2) * R12 * R32, Precision(2) * R13 * R33, R12 * R33 + R13 * R32, R11 * R33 + R13 * R31, R11 * R32 + R12 * R31,
        Precision(2) * R11 * R21, Precision(2) * R12 * R22, Precision(2) * R13 * R23, R12 * R23 + R13 * R22, R11 * R23 + R13 * R21, R11 * R22 + R12 * R21;
    return transformation;
}

} // namespace fem
