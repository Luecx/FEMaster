/**
 * @file left_cauchy_green.h
 * @brief Declares the left Cauchy-Green tensor b = F F^T.
 *
 * b is the spatial counterpart of C. It acts on current line elements and is the
 * natural input of spatially formulated hyperelastic models, for example
 * Neo-Hooke written in terms of b and J. It shares eigenvalues and invariants
 * with C, which are provided by the common `CauchyGreen` base.
 *
 * @see left_cauchy_green.cpp
 * @see cauchy_green.h
 *
 * @author Finn Eggers
 * @date 10.12.2026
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
