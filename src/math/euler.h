/**
 * @file euler.h
 * @brief Euler rotation matrices and analytical derivatives.
 */
#pragma once

#include "../core/types_eig.h"

namespace fem::math::euler {

// Right-handed rotations; angles are in radians.
Mat3 rotation_x(Precision angle);
Mat3 rotation_y(Precision angle);
Mat3 rotation_z(Precision angle);

// Analytical derivatives of the single-axis matrices with respect to angle.
Mat3 rotation_x_derivative(Precision angle);
Mat3 rotation_y_derivative(Precision angle);
Mat3 rotation_z_derivative(Precision angle);

// Fixed product Rx(x) * Ry(y) * Rz(z), acting on column vectors.
// Rz acts first, followed by Ry and Rx. Derivatives below differentiate
// this same product with respect to one angle while holding the others fixed.
Mat3 rotation_matrix(Precision x, Precision y, Precision z);
Mat3 derivative_rot_x(Precision x, Precision y, Precision z);
Mat3 derivative_rot_y(Precision x, Precision y, Precision z);
Mat3 derivative_rot_z(Precision x, Precision y, Precision z);

} // namespace fem::math::euler
