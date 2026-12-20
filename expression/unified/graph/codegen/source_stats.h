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

struct ScalarSourceStats {
    Index nodes=0,loads=0,constants=0,arithmetic=0,stores=0;
    Index matrix_products=0,matrix_arithmetic=0,fused_epilogues=0,epilogue_arithmetic=0;
    Index triangular_products=0;
};

} // namespace fem::tensor_expression::detail
