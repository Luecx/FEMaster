#include "solid_compare.h"
#include "../examples/hex8.h"

namespace solid_compare {

void legacy(const Case& c, Result& r) {
    namespace ex = fem::expression;
    static brick::SolidKernel kernel;
    kernel.bind(brick::X,ex::Tensor<ex::Shape<8,3>>{c.X});
    kernel.bind(brick::u,ex::Tensor<ex::Shape<8,3>>{c.u});
    kernel.bind(brick::xi,ex::Tensor<ex::Shape<3>>{c.xi});
    kernel.bind(brick::S,ex::Tensor<ex::Shape<6>>{c.S});
    kernel.evaluate();
    r.E=kernel.get(brick::E).values;
    r.B=kernel.get(brick::B).values;
    r.G=kernel.get(brick::Kgeo).values;
    r.det=kernel.get(brick::detJ)[0];
}

} // namespace solid_compare
