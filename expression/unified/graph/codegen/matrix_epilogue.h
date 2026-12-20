#pragma once
#include "../sparsity.h"
#include <bit>
#include <iomanip>
#include <limits>
#include <map>
#include <memory>
#include <ostream>
#include <string>
#include <tuple>
#include <vector>

namespace fem::tensor_expression::detail {

// Recognize a terminal dense product with optional per-entry additions
// and one shared scalar factor. The output may be transposed. Nothing may
// consume the product elsewhere, so it need not have a full result buffer.
struct MatrixEpilogue {
    Index matrix=invalid_node,scale=invalid_node;
    bool transpose=false;
    std::vector<Index> extra;
    std::vector<std::vector<Index>> roots;
};

} // namespace fem::tensor_expression::detail
