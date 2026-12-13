/**
 * @file euler.cpp
 * @brief Implements Cartesian Euler rotations and their analytical derivatives.
 *
 * Single-axis rotations are assembled explicitly from sine and cosine of the
 * supplied angle. Their derivatives follow directly from the trigonometric
 * expressions and retain the same right-handed active rotation convention.
 * All angles and differentiation variables are expressed in radians.
 *
 * The composed rotation is Rx(x) * Ry(y) * Rz(z), acting on column vectors.
 * Each partial derivative follows the product rule by replacing exactly one
 * rotation factor with its analytical derivative while leaving the other
 * factors and their order unchanged. This provides orientation sensitivities
 * without finite differences or coordinate-system construction.
 *
 * The implementation is independent of model definitions, material history
 * and solver state. Finite-element consumers use these matrices to construct
 * material orientations and differentiate orientation-dependent quantities.
 *
 * @see math::so3
 */
#include "euler.h"

#include <cmath>

namespace fem::math::euler {

/** @brief Rotation about x. */
Mat3 rotation_x(Precision angle) {
    const Precision c = std::cos(angle), s = std::sin(angle);
    Mat3 rotation;
    rotation << 1, 0, 0,
                0, c, -s,
                0, s, c;
    return rotation;
}

/** @brief Rotation about y. */
Mat3 rotation_y(Precision angle) {
    const Precision c = std::cos(angle), s = std::sin(angle);
    Mat3 rotation;
    rotation << c, 0, s,
                0, 1, 0,
               -s, 0, c;
    return rotation;
}

/** @brief Rotation about z. */
Mat3 rotation_z(Precision angle) {
    const Precision c = std::cos(angle), s = std::sin(angle);
    Mat3 rotation;
    rotation << c, -s, 0,
                s, c, 0,
                0, 0, 1;
    return rotation;
}

/** @brief Derivative of the x rotation. */
Mat3 rotation_x_derivative(Precision angle) {
    const Precision c = std::cos(angle), s = std::sin(angle);
    Mat3 derivative;
    derivative << 0, 0, 0,
                  0, -s, -c,
                  0, c, -s;
    return derivative;
}

/** @brief Derivative of the y rotation. */
Mat3 rotation_y_derivative(Precision angle) {
    const Precision c = std::cos(angle), s = std::sin(angle);
    Mat3 derivative;
    derivative << -s, 0, c,
                   0, 0, 0,
                  -c, 0, -s;
    return derivative;
}

/** @brief Derivative of the z rotation. */
Mat3 rotation_z_derivative(Precision angle) {
    const Precision c = std::cos(angle), s = std::sin(angle);
    Mat3 derivative;
    derivative << -s, -c, 0,
                   c, -s, 0,
                   0, 0, 0;
    return derivative;
}

/**
 * @brief Composes the fixed Euler rotation product.
 *
 * The right-handed active rotation is Rx(x) * Ry(y) * Rz(z), acting on
 * column vectors, so Rz acts first, then Ry and finally Rx. All angles
 * are in radians. The analytical derivatives use this same convention.
 */
Mat3 rotation_matrix(Precision x, Precision y, Precision z) {
    return rotation_x(x) * rotation_y(y) * rotation_z(z);
}

/**
 * @brief Partial derivative with respect to the x angle.
 *
 * Differentiate Rx while preserving the ordered product Ry * Rz.
 */
Mat3 derivative_rot_x(Precision x, Precision y, Precision z) {
    return rotation_x_derivative(x) * rotation_y(y) * rotation_z(z);
}

/**
 * @brief Partial derivative with respect to the y angle.
 *
 * Differentiate the middle factor Ry, retaining Rx on the left and Rz on the right.
 */
Mat3 derivative_rot_y(Precision x, Precision y, Precision z) {
    return rotation_x(x) * rotation_y_derivative(y) * rotation_z(z);
}

/**
 * @brief Partial derivative with respect to the z angle.
 *
 * Differentiate Rz while preserving the ordered product Rx * Ry.
 */
Mat3 derivative_rot_z(Precision x, Precision y, Precision z) {
    return rotation_x(x) * rotation_y(y) * rotation_z_derivative(z);
}

} // namespace fem::math::euler
