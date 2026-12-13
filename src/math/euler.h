/**
 * @file euler.h
 * @brief Declares Cartesian Euler rotation matrices and analytical derivatives.
 *
 * The Euler utilities provide right-handed rotations about the individual
 * Cartesian axes and their analytical derivatives with respect to the rotation
 * angle. All angles are expressed in radians and matrices act on column vectors.
 *
 * The composed rotation uses the fixed convention R = Rx(x) * Ry(y) * Rz(z),
 * such that the z rotation acts first, followed by y and x. Partial derivatives
 * of the composed matrix differentiate the corresponding factor while holding
 * the other two angles fixed and preserving the multiplication order.
 *
 * These functions support orientation-sensitive finite-element calculations
 * without requiring the construction of a named coordinate-system definition.
 * Euler angles are distinct from the rotation-vector representation implemented
 * by the SO(3) utilities. Consumers remain responsible for applying the rotation
 * matrices and their derivatives to constitutive tensors and other quantities.
 *
 * @see math::so3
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
Mat3 rotation_matrix (Precision x, Precision y, Precision z);
Mat3 derivative_rot_x(Precision x, Precision y, Precision z);
Mat3 derivative_rot_y(Precision x, Precision y, Precision z);
Mat3 derivative_rot_z(Precision x, Precision y, Precision z);

} // namespace fem::math::euler
