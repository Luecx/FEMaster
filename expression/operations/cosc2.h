#pragma once
#include "rodrigues.h"

namespace fem::tensor_expression {

/**
 * @brief Rodrigues coefficient cosc2(x) = (1 - cos(sqrt(x))) / x.
 *
 * All behaviour is inherited from Rodrigues.
 */
struct Cosc2 : Rodrigues<Cosc2, false> {
    constexpr bool operator==(const Cosc2&) const = default;
};

} // namespace fem::tensor_expression
