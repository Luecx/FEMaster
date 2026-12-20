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
#include "scalar_graph.h"

namespace fem::tensor_expression::detail {

struct ScalarProgram {
    ScalarGraph graph;
    Index inputs=0;
    std::vector<std::vector<Index>> outputs;
    // Five boundaries describe four adjacent, complete scalar recipes.
    // These are annotations only: neither values nor dependencies change.
    std::vector<std::array<Index,5>> schedule_groups;
};

} // namespace fem::tensor_expression::detail
