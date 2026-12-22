/**
 * @file so3.cpp
 * @brief Implements finite 3D rotations and their derivatives.
 *
 * The exponential map and the right Jacobian share the form
 *
 *     F(phi) = I + a(s) Omega + b(s) Omega^2,   Omega = skew(phi),   s = phi . phi,
 *
 * and differ only in the scalar coefficients a and b. The matrix derivatives
 * are therefore implemented once for general coefficients.
 *
 * @see so3.h
 */

#include "so3.h"

#include "vec_util.h"

#include <cmath>

#include <Eigen/Geometry>

namespace fem::math::so3 {

namespace {

using fem::math::skew;

struct MapCoefficients {
    Precision a     = Precision(0);
    Precision b     = Precision(0);
    Precision a_s   = Precision(0);
    Precision b_s   = Precision(0);
    Precision a_ss  = Precision(0);
    Precision b_ss  = Precision(0);
};


MapCoefficients rotation_coefficients(Precision angle_squared) {
    MapCoefficients coefficients;

    if (angle_squared < Precision(1e-4)) {
        const Precision s2 = angle_squared * angle_squared;
        const Precision s3 = s2 * angle_squared;

        coefficients.a    = Precision(1)
                          - angle_squared / Precision(6)
                          + s2            / Precision(120)
                          - s3            / Precision(5040);
        coefficients.b    = Precision(0.5)
                          - angle_squared / Precision(24)
                          + s2            / Precision(720)
                          - s3            / Precision(40320);
        coefficients.a_s  = -Precision(1) / Precision(6)
                          + angle_squared / Precision(60)
                          - s2            / Precision(1680)
                          + s3            / Precision(90720);
        coefficients.b_s  = -Precision(1) / Precision(24)
                          + angle_squared / Precision(360)
                          - s2            / Precision(13440)
                          + s3            / Precision(907200);
        coefficients.a_ss = Precision(1) / Precision(60)
                          - angle_squared / Precision(840)
                          + s2            / Precision(30240);
        coefficients.b_ss = Precision(1) / Precision(360)
                          - angle_squared / Precision(6720)
                          + s2            / Precision(302400);

        return coefficients;
    }

    const Precision angle        = std::sqrt(angle_squared);
    const Precision angle_cubed  = angle_squared * angle;
    const Precision angle_fourth = angle_squared * angle_squared;
    const Precision angle_fifth  = angle_fourth * angle;
    const Precision angle_sixth  = angle_fourth * angle_squared;
    const Precision sin_angle    = std::sin(angle);
    const Precision cos_angle    = std::cos(angle);

    coefficients.a    = sin_angle / angle;
    coefficients.b    = (Precision(1) - cos_angle) / angle_squared;
    coefficients.a_s  = (angle * cos_angle - sin_angle)
                      / (Precision(2) * angle_cubed);
    coefficients.b_s  = (Precision(0.5) * angle * sin_angle
                       + cos_angle - Precision(1))
                      / angle_fourth;
    coefficients.a_ss = (-angle_squared * sin_angle
                       - Precision(3) * angle * cos_angle
                       + Precision(3) * sin_angle)
                      / (Precision(4) * angle_fifth);
    coefficients.b_ss = (angle_squared * cos_angle
                       - Precision(5) * angle * sin_angle
                       - Precision(8) * cos_angle
                       + Precision(8))
                      / (Precision(4) * angle_sixth);

    return coefficients;
}


std::array<Mat3, 3> rotation_generators() {
    return {
        skew(Vec3::UnitX()),
        skew(Vec3::UnitY()),
        skew(Vec3::UnitZ())
    };
}

/**
 * @brief Evaluates the coefficients of the right Jacobian and their derivatives.
 *
 * With the exponential-map coefficients a = sin(t) / t and
 * b = (1 - cos(t)) / t^2 the right Jacobian reads
 *
 *     J_r = I - b Omega + c Omega^2,   c = (1 - a) / s,   s = t^2.
 *
 * Differentiating c s = 1 - a with respect to s gives the recursion
 *
 *     c_s  = (-a_s  - c    ) / s,
 *     c_ss = (-a_ss - 2 c_s) / s.
 *
 * Small angles use the Taylor series of c.
 *
 * @param angle_squared Squared rotation angle s.
 * @return Coefficients of Omega and Omega^2 with first and second derivatives in s.
 */
MapCoefficients right_jacobian_coefficients(Precision angle_squared) {
    const MapCoefficients rotation = rotation_coefficients(angle_squared);

    // The linear coefficient is the negative quadratic one of the rotation
    MapCoefficients coefficients;
    coefficients.a    = -rotation.b;
    coefficients.a_s  = -rotation.b_s;
    coefficients.a_ss = -rotation.b_ss;

    // Series of c around the zero rotation
    if (angle_squared < Precision(1e-4)) {
        const Precision s2 = angle_squared * angle_squared;

        coefficients.b    = Precision(1) / Precision(6)
                          - angle_squared / Precision(120)
                          + s2            / Precision(5040);
        coefficients.b_s  = -Precision(1) / Precision(120)
                          + angle_squared / Precision(2520)
                          - s2            / Precision(120960);
        coefficients.b_ss = Precision(1) / Precision(2520)
                          - angle_squared / Precision(60480)
                          + s2            / Precision(3326400);
        return coefficients;
    }

    // Closed form through the recursion
    coefficients.b    = (Precision(1)   - rotation.a                      ) / angle_squared;
    coefficients.b_s  = (-rotation.a_s  - coefficients.b                  ) / angle_squared;
    coefficients.b_ss = (-rotation.a_ss - Precision(2) * coefficients.b_s) / angle_squared;
    return coefficients;
}


void map_first_derivatives(
    const MapCoefficients& coefficients,
    const Vec3&            rotation_vector,
    Mat3&                  value,
    std::array<Mat3, 3>&   first_derivatives
) {
    const Mat3 omega         = skew(rotation_vector);
    const Mat3 omega_squared = omega * omega;
    const auto generators    = rotation_generators();

    value = Mat3::Identity()
          + coefficients.a * omega
          + coefficients.b * omega_squared;

    for (Index i = 0; i < 3; ++i) {
        const Precision a_i = Precision(2)
                            * coefficients.a_s
                            * rotation_vector(i);
        const Precision b_i = Precision(2)
                            * coefficients.b_s
                            * rotation_vector(i);

        const Mat3 omega_squared_derivative = generators[i] * omega
                                            + omega * generators[i];

        first_derivatives[i] = a_i * omega
                             + coefficients.a * generators[i]
                             + b_i * omega_squared
                             + coefficients.b * omega_squared_derivative;
    }
}


void map_second_derivatives(
    const MapCoefficients&              coefficients,
    const Vec3&                         rotation_vector,
    Mat3&                               value,
    std::array<Mat3, 3>&                first_derivatives,
    std::array<std::array<Mat3, 3>, 3>& second_derivatives
) {
    const Mat3 omega         = skew(rotation_vector);
    const Mat3 omega_squared = omega * omega;
    const auto generators    = rotation_generators();

    std::array<Mat3, 3> omega_squared_derivatives;

    value = Mat3::Identity()
          + coefficients.a * omega
          + coefficients.b * omega_squared;

    for (Index i = 0; i < 3; ++i) {
        const Precision a_i = Precision(2)
                            * coefficients.a_s
                            * rotation_vector(i);
        const Precision b_i = Precision(2)
                            * coefficients.b_s
                            * rotation_vector(i);

        omega_squared_derivatives[i] = generators[i] * omega
                                     + omega * generators[i];

        first_derivatives[i] = a_i * omega
                             + coefficients.a * generators[i]
                             + b_i * omega_squared
                             + coefficients.b * omega_squared_derivatives[i];
    }

    for (Index i = 0; i < 3; ++i) {
        const Precision a_i = Precision(2)
                            * coefficients.a_s
                            * rotation_vector(i);
        const Precision b_i = Precision(2)
                            * coefficients.b_s
                            * rotation_vector(i);

        for (Index j = 0; j < 3; ++j) {
            const Precision delta = i == j ? Precision(1) : Precision(0);

            const Precision a_j = Precision(2)
                                * coefficients.a_s
                                * rotation_vector(j);
            const Precision b_j = Precision(2)
                                * coefficients.b_s
                                * rotation_vector(j);

            const Precision a_ij = Precision(4)
                                 * coefficients.a_ss
                                 * rotation_vector(i)
                                 * rotation_vector(j)
                                 + Precision(2)
                                 * coefficients.a_s
                                 * delta;
            const Precision b_ij = Precision(4)
                                 * coefficients.b_ss
                                 * rotation_vector(i)
                                 * rotation_vector(j)
                                 + Precision(2)
                                 * coefficients.b_s
                                 * delta;

            second_derivatives[i][j] =
                  a_ij * omega
                + a_i  * generators[j]
                + a_j  * generators[i]
                + b_ij * omega_squared
                + b_i  * omega_squared_derivatives[j]
                + b_j  * omega_squared_derivatives[i]
                + coefficients.b
                * (generators[i] * generators[j]
                 + generators[j] * generators[i]);
        }
    }
}

} // namespace


Mat3 rotation_matrix(const Vec3& rotation_vector) {
    const auto coefficients = rotation_coefficients(rotation_vector.squaredNorm());

    const Mat3 omega         = skew(rotation_vector);
    const Mat3 omega_squared = omega * omega;

    return Mat3::Identity()
         + coefficients.a * omega
         + coefficients.b * omega_squared;
}


void rotation_matrix_first_derivatives(
    const Vec3&          rotation_vector,
    Mat3&                rotation,
    std::array<Mat3, 3>& first_derivatives
) {
    map_first_derivatives(
        rotation_coefficients(rotation_vector.squaredNorm()),
        rotation_vector,
        rotation,
        first_derivatives
    );
}


void rotation_matrix_second_derivatives(
    const Vec3&                         rotation_vector,
    Mat3&                               rotation,
    std::array<Mat3, 3>&                first_derivatives,
    std::array<std::array<Mat3, 3>, 3>& second_derivatives
) {
    map_second_derivatives(
        rotation_coefficients(rotation_vector.squaredNorm()),
        rotation_vector,
        rotation,
        first_derivatives,
        second_derivatives
    );
}


/**
 * @brief Evaluates the rotation logarithm phi = Log(R).
 *
 * The rotation angle lies in [0, pi]. The logarithm is differentiable below
 * 180 degrees; callers that need a unique axis have to stay below that angle.
 *
 * @param rotation Proper orthogonal matrix.
 * @return Rotation vector, zero for the identity.
 */
Vec3 rotation_vector(const Mat3& rotation) {
    const Eigen::AngleAxis<Precision> angle_axis(rotation);
    return angle_axis.angle() * angle_axis.axis();
}


/**
 * @brief Evaluates the right Jacobian of the exponential map.
 *
 * @param rotation_vector Rotation vector phi.
 * @return J_r(phi) = I - b Omega + c Omega^2.
 */
Mat3 right_jacobian(const Vec3& rotation_vector) {
    const auto coefficients = right_jacobian_coefficients(rotation_vector.squaredNorm());
    const Mat3 omega        = skew(rotation_vector);

    return Mat3::Identity()
         + coefficients.a * omega
         + coefficients.b * omega * omega;
}


/**
 * @brief Evaluates the right Jacobian and its first derivatives.
 *
 * @param rotation_vector   Rotation vector phi.
 * @param jacobian          Receives J_r(phi).
 * @param first_derivatives Receives dJ_r / dphi_i.
 */
void right_jacobian_first_derivatives(
    const Vec3&          rotation_vector,
    Mat3&                jacobian,
    std::array<Mat3, 3>& first_derivatives
) {
    map_first_derivatives(
        right_jacobian_coefficients(rotation_vector.squaredNorm()),
        rotation_vector,
        jacobian,
        first_derivatives
    );
}


/**
 * @brief Evaluates the right Jacobian with first and second derivatives.
 *
 * @param rotation_vector    Rotation vector phi.
 * @param jacobian           Receives J_r(phi).
 * @param first_derivatives  Receives dJ_r / dphi_i.
 * @param second_derivatives Receives d2J_r / (dphi_i dphi_j).
 */
void right_jacobian_second_derivatives(
    const Vec3&                         rotation_vector,
    Mat3&                               jacobian,
    std::array<Mat3, 3>&                first_derivatives,
    std::array<std::array<Mat3, 3>, 3>& second_derivatives
) {
    map_second_derivatives(
        right_jacobian_coefficients(rotation_vector.squaredNorm()),
        rotation_vector,
        jacobian,
        first_derivatives,
        second_derivatives
    );
}

} // namespace fem::math::so3
