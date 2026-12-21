#pragma once
#include "../sparse/make_sparse_plan.h"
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

};

} // namespace fem::tensor_expression::detail
