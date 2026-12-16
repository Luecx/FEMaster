#include "solid_unified.h"
#include "../../expression/unified/hex8.h"

namespace solid_bench_detail {
namespace ub = unified_brick;
struct UnifiedSolid::Impl {
    ub::SolidKernel kernel;
};
UnifiedSolid::UnifiedSolid() : impl(new Impl{}) {}
UnifiedSolid::~UnifiedSolid() { delete impl; }

void UnifiedSolid::run(const std::array<double,24>& X, const std::array<double,24>& u,
                       const std::array<double,3>& xi, const std::array<double,6>& S,
                       std::array<double,6>& E, std::array<double,144>& B,
                       std::array<double,576>& G, double& det) {
    auto& k = impl->kernel;
    k.bind(ub::X, ub::Tensor<ub::Shape<8,3>>{X});
    k.bind(ub::u, ub::Tensor<ub::Shape<8,3>>{u});
    k.bind(ub::xi, ub::Tensor<ub::Shape<3>>{xi});
    k.bind(ub::S, ub::Tensor<ub::Shape<6>>{S});
    k.evaluate();
    E = k.get(ub::E).values;
    B = k.get(ub::B).values;
    G = k.get(ub::G).values;
    det = k.get(ub::detJ)[0];
}

std::size_t UnifiedSolid::graph_nodes() { return ub::SolidKernel::graph_nodes; }
std::size_t UnifiedSolid::storage_bytes() { return sizeof(ub::SolidKernel); }
}
