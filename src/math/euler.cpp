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

/**
 * @brief Returns the right-handed rotation matrix about the x axis.
 *
 * The standard sine/cosine matrix acts on Cartesian column vectors and leaves
 * the x component unchanged. Its columns are the rotated Cartesian unit directions.
 *
 * @param angle Rotation angle in radians.
 * @return Proper orthonormal matrix Rx(angle).
 */
Mat3 rotation_x(Precision angle) {
    const Precision c = std::cos(angle);
    const Precision s = std::sin(angle);

    // Assemble the analytical matrix in row-major component order.
    Mat3 rotation;
    rotation << 1, 0,  0,
                0, c, -s,
                0, s,  c;
    return rotation;
}

/**
 * @brief Returns the right-handed rotation matrix about the y axis.
 *
 * The standard sine/cosine matrix acts on Cartesian column vectors and leaves
 * the y component unchanged. Its columns are the rotated Cartesian unit directions.
 *
 * @param angle Rotation angle in radians.
 * @return Proper orthonormal matrix Ry(angle).
 */
Mat3 rotation_y(Precision angle) {
    const Precision c = std::cos(angle);
    const Precision s = std::sin(angle);

    // Assemble the analytical matrix in row-major component order.
    Mat3 rotation;
    rotation <<  c, 0, s,
                 0, 1, 0,
                -s, 0, c;
    return rotation;
}

/**
 * @brief Returns the right-handed rotation matrix about the z axis.
 *
 * The standard sine/cosine matrix acts on Cartesian column vectors and leaves
 * the z component unchanged. Its columns are the rotated Cartesian unit directions.
 *
 * @param angle Rotation angle in radians.
 * @return Proper orthonormal matrix Rz(angle).
 */
Mat3 rotation_z(Precision angle) {
    const Precision c = std::cos(angle);
    const Precision s = std::sin(angle);

    // Assemble the analytical matrix in row-major component order.
    Mat3 rotation;
    rotation << c, -s, 0,
                s,  c, 0,
                0,  0, 1;
    return rotation;
}

/**
 * @brief Returns the analytical derivative of Rx with respect to its angle.
 *
 * Differentiate each sine/cosine entry of Rx: d(cos)/da = -sin and
 * d(sin)/da = cos. The constant x row and column vanish.
 *
 * @param angle Rotation angle in radians.
 * @return dRx/dangle.
 */
Mat3 rotation_x_derivative(Precision angle) {
    const Precision c = std::cos(angle);
    const Precision s = std::sin(angle);

    // Entry-wise derivative of the x rotation matrix.
    Mat3 derivative;
    derivative << 0,  0,  0,
                  0, -s, -c,
                  0,  c, -s;
    return derivative;
}

/**
 * @brief Returns the analytical derivative of Ry with respect to its angle.
 *
 * Differentiate each sine/cosine entry of Ry: d(cos)/da = -sin and
 * d(sin)/da = cos. The constant y row and column vanish.
 *
 * @param angle Rotation angle in radians.
 * @return dRy/dangle.
 */
Mat3 rotation_y_derivative(Precision angle) {
    const Precision c = std::cos(angle);
    const Precision s = std::sin(angle);

    // Entry-wise derivative of the y rotation matrix.
    Mat3 derivative;
    derivative << -s, 0,  c,
                   0, 0,  0,
                  -c, 0, -s;
    return derivative;
}

/**
 * @brief Returns the analytical derivative of Rz with respect to its angle.
 *
 * Differentiate each sine/cosine entry of Rz: d(cos)/da = -sin and
 * d(sin)/da = cos. The constant z row and column vanish.
 *
 * @param angle Rotation angle in radians.
 * @return dRz/dangle.
 */
Mat3 rotation_z_derivative(Precision angle) {
    const Precision c = std::cos(angle);
    const Precision s = std::sin(angle);

    // Entry-wise derivative of the z rotation matrix.
    Mat3 derivative;
    derivative << -s, -c, 0,
                   c, -s, 0,
                   0,  0, 0;
    return derivative;
}

/**
 * @brief Composes the fixed Euler rotation product.
 *
 * The right-handed active rotation is Rx(x) * Ry(y) * Rz(z), acting on
 * column vectors, so Rz acts first, then Ry and finally Rx. All angles
 * are in radians. The analytical derivatives use this same convention.
 *
 * @param x Rotation angle about x in radians.
 * @param y Rotation angle about y in radians.
 * @param z Rotation angle about z in radians.
 * @return Rotation matrix Rx(x) * Ry(y) * Rz(z).
 */
Mat3 rotation_matrix(Precision x, Precision y, Precision z) {
    return rotation_x(x) * rotation_y(y) * rotation_z(z);
}

/**
 * @brief Partial derivative with respect to the x angle.
 *
 * Differentiate Rx while preserving the ordered product Ry * Rz.
 *
 * @param x Rotation angle about x in radians.
 * @param y Rotation angle about y in radians.
 * @param z Rotation angle about z in radians.
 * @return Partial derivative of the composed rotation with respect to x.
 */
Mat3 derivative_rot_x(Precision x, Precision y, Precision z) {
    return rotation_x_derivative(x) * rotation_y(y) * rotation_z(z);
}

/**
 * @brief Partial derivative with respect to the y angle.
 *
 * Differentiate the middle factor Ry, retaining Rx on the left and Rz on the right.
 *
 * @param x Rotation angle about x in radians.
 * @param y Rotation angle about y in radians.
 * @param z Rotation angle about z in radians.
 * @return Partial derivative of the composed rotation with respect to y.
 */
Mat3 derivative_rot_y(Precision x, Precision y, Precision z) {
    return rotation_x(x) * rotation_y_derivative(y) * rotation_z(z);
}

/**
 * @brief Partial derivative with respect to the z angle.
 *
 * Differentiate Rz while preserving the ordered product Rx * Ry.
 *
 * @param x Rotation angle about x in radians.
 * @param y Rotation angle about y in radians.
 * @param z Rotation angle about z in radians.
 * @return Partial derivative of the composed rotation with respect to z.
 */
Mat3 derivative_rot_z(Precision x, Precision y, Precision z) {
    return rotation_x(x) * rotation_y(y) * rotation_z_derivative(z);
}

} // namespace fem::math::euler
