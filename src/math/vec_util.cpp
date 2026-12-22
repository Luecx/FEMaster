#include "vec_util.h"

#include "../core/core.h"

namespace fem { namespace math {

Vec3 normalized(Vec3 v) {
    const Precision n = v.norm();
    logging::error(n > Precision(1e-14),
        "Unable to normalise vector");
    return v / n;
}

Mat3 skew(const Vec3& v) {
    Mat3 S;
    S << Precision(0), -v(2),       v(1),
         v(2),        Precision(0), -v(0),
        -v(1),        v(0),        Precision(0);
    return S;
}

/**
 * @brief Extracts the axial vector of the skew-symmetric matrix part.
 *
 * @param matrix Arbitrary 3 x 3 matrix A.
 * @return Vector v with skew(v) = (A - A^T) / 2.
 */
Vec3 vee(const Mat3& matrix) {
    return Precision(0.5) * Vec3(
        matrix(2, 1) - matrix(1, 2),
        matrix(0, 2) - matrix(2, 0),
        matrix(1, 0) - matrix(0, 1)
    );
}

} } // namespace fem::math
