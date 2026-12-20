#pragma once
#include "kernel.h"

namespace fem::tensor_expression {

template<class Definition>
auto compile(Definition) {
    static_assert(std::is_empty_v<Definition>,"compile expects a stateless graph definition");
    return Kernel<Definition>{};
}

} // namespace fem::tensor_expression
