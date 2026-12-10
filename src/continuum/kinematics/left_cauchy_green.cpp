/**
 * @file left_cauchy_green.cpp
 * @brief Implements construction of the left Cauchy-Green tensor.
 *
 * The implementation reuses the `CauchyGreen` storage while preserving the
 * spatial-metric type, so it cannot be confused with C in material models.
 *
 * @see left_cauchy_green.h
 *
 * @author Finn Eggers
 * @date 10.12.2026
 */

#include "left_cauchy_green.h"

namespace fem {

// Preserve the spatial-metric type while using common Cauchy-Green storage
LeftCauchyGreen::LeftCauchyGreen(const Mat3& tensor)
    : CauchyGreen(tensor) {}

} // namespace fem
