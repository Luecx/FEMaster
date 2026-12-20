#pragma once
#include "rodrigues.h"

namespace fem::tensor_expression {

/**
 * @brief Rodrigues coefficient sinc2(x) = sin(sqrt(x)) / sqrt(x).
 *
 * All behaviour is inherited from Rodrigues.
 */
struct Sinc2 : Rodrigues<Sinc2, true> {
    constexpr bool operator==(const Sinc2&) const = default;
};

} // namespace fem::tensor_expression
