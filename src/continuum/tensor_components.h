/**
 * @file tensor_components.h
 * @brief Converts symmetric tensors to Voigt vectors and back.
 *
 * Strains and metrics store engineering shears 2 T_ij, stresses store physical
 * shears T_ij. Both use the order [xx, yy, zz, yz, xz, xy] and differ only in the
 * shear scale.
 *
 * @see strain.h
 * @see stress.h
 * @see cauchy_green.h
 *
 * @author Finn Eggers
 * @date 02.01.2027
 */

#pragma once

#include "../core/types_eig.h"

namespace fem::continuum::detail {

/**
 * @brief Extracts the symmetric part of a tensor as a Voigt vector.
 *
 * Normal entries are copied. With the scale s the shear entries are
 *
 *     v_ij = s * 0.5 * (T_ij + T_ji).
 *
 * @param tensor Tensor whose symmetric part is stored.
 * @param shear_scale 2 for engineering shear, 1 for physical shear.
 * @return Components ordered as [xx, yy, zz, yz, xz, xy].
 */
inline Vec6 symmetric_to_voigt(const Mat3& tensor, Precision shear_scale) {
    // Combine the average of both triangles with the shear scale
    const Precision half_scale = Precision(0.5) * shear_scale;

    Vec6 out;
    out << tensor(0, 0), tensor(1, 1), tensor(2, 2),
           half_scale * (tensor(1, 2) + tensor(2, 1)),
           half_scale * (tensor(0, 2) + tensor(2, 0)),
           half_scale * (tensor(0, 1) + tensor(1, 0));
    return out;
}

/**
 * @brief Builds the symmetric tensor from a Voigt vector.
 *
 * Every scaled shear component enters both symmetric entries,
 * T_ij = T_ji = s v_ij. The scale is the inverse of the one used by
 * `symmetric_to_voigt()`.
 *
 * @param voigt Components ordered as [xx, yy, zz, yz, xz, xy].
 * @param shear_scale 0.5 for engineering shear, 1 for physical shear.
 * @return Symmetric tensor.
 */
inline Mat3 voigt_to_symmetric(const Vec6& voigt, Precision shear_scale) {
    // Convert the stored shear components to tensor components
    const Precision yz = shear_scale * voigt(3);
    const Precision xz = shear_scale * voigt(4);
    const Precision xy = shear_scale * voigt(5);

    // Write both symmetric entries of every shear component
    Mat3 out;
    out << voigt(0), xy, xz,
           xy, voigt(1), yz,
           xz, yz, voigt(2);
    return out;
}

} // namespace fem::continuum::detail
