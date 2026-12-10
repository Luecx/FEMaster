/**
 * @file right_cauchy_green.h
 * @brief Declares the right Cauchy-Green tensor C = F^T F.
 *
 * C is the metric of the current configuration expressed on reference line
 * elements. It is the natural input of hyperelastic and finite-strain plasticity
 * models formulated in the reference configuration and converts to both material
 * strain measures of the library, Green-Lagrange and Hencky strain.
 *
 * @see right_cauchy_green.cpp
 * @see cauchy_green.h
 *
 * @author Finn Eggers
 * @date 10.12.2026
 */

#pragma once

#include "cauchy_green.h"

namespace fem {

struct VolumeStrainGreenLagrange;
struct VolumeStrainHencky;

// Material metric C = F^T F defined in the reference configuration
struct RightCauchyGreen : CauchyGreen {
    // Constructs the identity metric of the undeformed state
    RightCauchyGreen() = default;

    // Constructs from the symmetric tensor C
    explicit RightCauchyGreen(const Mat3& tensor);

    // Returns E = 0.5 * (C - I)
    [[nodiscard]] VolumeStrainGreenLagrange green_lagrange() const;

    // Returns H = 0.5 * ln(C)
    [[nodiscard]] VolumeStrainHencky        hencky()         const;
};

} // namespace fem
