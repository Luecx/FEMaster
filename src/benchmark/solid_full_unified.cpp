#include "solid_full_unified.h"
#include "../../expression/unified/hex8_full.h"

namespace solid_full {
namespace ub = unified_brick;

static void add_ip(const Case& c,const std::array<double,3>& xi,Stiffness& K) {
    ub::FullSolidKernel kernel;
    kernel.bind<0>(ub::Tensor<ub::Shape<8,3>>{c.X});
    kernel.bind<1>(ub::Tensor<ub::Shape<8,3>>{c.u});
    kernel.bind<2>(ub::Tensor<ub::Shape<3>>{xi});
    kernel.bind<3>(ub::Tensor<ub::Shape<6,6>>{c.C});
    kernel.bind<4>(ub::Tensor<ub::Shape<>>{{1.}});
    kernel.evaluate();
    kernel.add_into<0>(K);
}

void unified_ip(const Case& c,const std::array<double,3>& xi,Stiffness& K) {
    K.fill(0.);
    add_ip(c,xi,K);
}

void unified(const Case& c,Stiffness& K) {
    K.fill(0.);
    for (const auto& xi:points) add_ip(c,xi,K);
}
std::size_t graph_nodes() { return ub::FullSolidKernel::graph_nodes; }
std::size_t storage_bytes() { return sizeof(ub::FullSolidKernel); }
std::size_t numerical_recipes() { return ub::FullSolidKernel::numerical_recipes; }
std::size_t contraction_terms() { return ub::FullSolidKernel::contraction_terms; }

} // namespace solid_full
