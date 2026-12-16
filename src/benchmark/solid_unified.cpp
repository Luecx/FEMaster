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
    k.bind<0>(ub::Tensor<ub::Shape<8,3>>{X});
    k.bind<1>(ub::Tensor<ub::Shape<8,3>>{u});
    k.bind<2>(ub::Tensor<ub::Shape<3>>{xi});
    k.bind<3>(ub::Tensor<ub::Shape<6>>{S});
    k.evaluate();
    E = k.get<0>().values;
    B = k.get<1>().values;
    G = k.get<2>().values;
    det = k.get<3>()[0];
}

std::size_t UnifiedSolid::graph_nodes() { return ub::SolidKernel::graph_nodes; }
std::size_t UnifiedSolid::storage_bytes() { return sizeof(ub::SolidKernel); }
std::size_t UnifiedSolid::dense_storage_bytes() { return ub::SolidKernel::dense_storage_bytes; }
std::size_t UnifiedSolid::numerical_recipes() { return ub::SolidKernel::numerical_recipes; }
std::size_t UnifiedSolid::contraction_terms() { return ub::SolidKernel::contraction_terms; }
}
