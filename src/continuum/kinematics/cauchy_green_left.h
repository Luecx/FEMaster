/**
 * @file cauchy_green_left.h
 * @brief Declares the left Cauchy-Green tensor b = F F^T.
 *
 * b is the spatial counterpart of C. It acts on current line elements and is the
 * natural input of spatially formulated hyperelastic models, for example
 * Neo-Hooke written in terms of b and J. It shares eigenvalues, invariants and
 * the volume ratio with C, which are provided by the common `CauchyGreen` base.
 *
 * @see cauchy_green_left.cpp
 * @see cauchy_green.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#pragma once

#include "cauchy_green.h"

namespace fem {

// Spatial metric b = F F^T defined in the current configuration
struct LeftCauchyGreen : CauchyGreen {
    // Constructs the identity metric of the undeformed state
    LeftCauchyGreen() = default;

    // Constructs from the symmetric tensor b
    explicit LeftCauchyGreen(const Mat3& tensor);
};

} // namespace fem
