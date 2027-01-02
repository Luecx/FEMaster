/**
 * @file tensor_components.h
 * @brief Conversions between tensor and vector representations of measures.
 */

#pragma once

#include "../core/types_eig.h"

namespace fem::continuum::detail {

// Symmetric part of a tensor in [xx, yy, zz, yz, xz, xy] order.
// shear_scale = 2 for engineering shear, 1 for physical shear.
inline Vec6 symmetric_to_voigt(const Mat3& tensor, Precision shear_scale) {
    const Precision half_scale = Precision(0.5) * shear_scale;
    Vec6 out;
    out << tensor(0, 0), tensor(1, 1), tensor(2, 2),
           half_scale * (tensor(1, 2) + tensor(2, 1)),
           half_scale * (tensor(0, 2) + tensor(2, 0)),
           half_scale * (tensor(0, 1) + tensor(1, 0));
    return out;
}

// shear_scale = 0.5 for engineering shear, 1 for physical shear.
inline Mat3 voigt_to_symmetric(const Vec6& voigt, Precision shear_scale) {
    const Precision yz = shear_scale * voigt(3);
    const Precision xz = shear_scale * voigt(4);
    const Precision xy = shear_scale * voigt(5);
    Mat3 out;
    out << voigt(0), xy, xz,
           xy, voigt(1), yz,
           xz, yz, voigt(2);
    return out;
}

} // namespace fem::continuum::detail
