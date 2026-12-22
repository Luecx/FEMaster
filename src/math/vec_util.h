/**
 * @file vec_util.h
 * @brief Small vector and tensor utility helpers.
 */

#pragma once

#include "../core/types_eig.h"

namespace fem { namespace math {

Vec3 normalized(Vec3 v);

Mat3 skew(const Vec3& v);

// Axial vector of the skew-symmetric part, inverse of skew()
Vec3 vee(const Mat3& matrix);

} } // namespace fem::math
