/**
 * @file cauchy_green.h
 * @brief Declares the common base of the right and left Cauchy-Green tensors.
 *
 * Both Cauchy-Green tensors are symmetric positive-definite metrics derived from
 * the deformation gradient:
 *
 *     C = F^T F    (right, material, acts on reference line elements)
 *     b = F F^T    (left,  spatial,  acts on current line elements)
 *
 * They share their eigenvalues, their principal invariants and the volume ratio
 * J = sqrt(det). This base provides exactly these shared quantities; the derived
 * types `RightCauchyGreen` and `LeftCauchyGreen` carry the configuration.
 *
 * The metric is stored as a full three-by-three matrix. It is used almost
 * exclusively inside tensor algebra (inverses, eigen decompositions, products),
 * where a Voigt representation would only add conversions.
 *
 * @see cauchy_green.cpp
 * @see cauchy_green_right.h
 * @see cauchy_green_left.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#pragma once

#include "../../core/types_eig.h"
#include "../../core/types_num.h"

namespace fem {

struct DeformationGradient;

/**
 * @brief Common storage and invariants of the Cauchy-Green deformation tensors.
 *
 * Default construction gives the identity metric of the undeformed state.
 * Symmetry is a caller precondition; the stored tensor is used as supplied.
 */
struct CauchyGreen {
    // Constructs the identity metric of the undeformed state
    CauchyGreen() = default;

    // Constructs from a symmetric positive-definite metric tensor
    explicit CauchyGreen(const Mat3& tensor);

    // Returns the stored metric by constant or mutable access
    [[nodiscard]] const Mat3& tensor() const;
    [[nodiscard]] Mat3&       tensor();

    // Checks whether the symmetric metric is finite and positive definite.
    [[nodiscard]] bool is_positive_definite() const;

    // Returns the volume ratio J = sqrt(det)
    [[nodiscard]] Precision           jacobian()   const;

    // Returns the inverse metric
    [[nodiscard]] Mat3                inverse()    const;

    // Returns the principal invariants [I1, I2, I3]
    [[nodiscard]] Vec3                invariants() const;

    // Returns the positive-definite square root: U = sqrt(C) or V = sqrt(b)
    [[nodiscard]] DeformationGradient stretch()    const;

protected:
    // Symmetric metric tensor
    Mat3 tensor_{Mat3::Identity()};
};

} // namespace fem
