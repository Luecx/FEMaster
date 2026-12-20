#include "../unified/hex8_full.h"
#include "../unified/graph/scalar_codegen.h"
#include <fstream>
#include <iostream>

int main(int argc,char** argv) {
    using namespace fem::tensor_expression::detail;
    if (argc!=2 && !(argc==3 && std::string(argv[2])=="--scheduled")) {
        std::cerr<<"usage: solid_full_codegen <output.cpp> [--scheduled]\n";return 1;
    }
    const bool scheduled=argc==3;
    try {
        const auto graph=lower_scalar<decltype(unified_brick::full_definition)>();
        std::ofstream out(argv[1]);
        if (!out) throw std::runtime_error("cannot write generated source");
        out<<"// Generated from unified_brick::full_definition. Do not edit.\n"
              "#include \"solid_full_unified.h\"\n#include <cmath>\n"
              "namespace solid_full {\n";
        const auto stats=emit_scalar_cpp(out,graph,"generated_add_ip",true,scheduled);
        const std::string name=scheduled?"ssa_scheduled":"ssa";
        out<<"void "<<name<<R"(_ip(const Case& c,const std::array<double,3>& xi,Stiffness& K) {
    K.fill(0.);
    const double w=1.;
    generated_add_ip(c.X.data(),c.u.data(),xi.data(),c.C.data(),&w,K.data());
}
void )"<<name<<R"((const Case& c,Stiffness& K) {
    K.fill(0.);
    const double w=1.;
    for (const auto& xi:points)
        generated_add_ip(c.X.data(),c.u.data(),xi.data(),c.C.data(),&w,K.data());
}
)";
        if (!scheduled) {
            out<<"std::size_t ssa_nodes() { return "<<stats.nodes<<"; }\n";
            out<<"std::size_t ssa_arithmetic() { return "<<stats.arithmetic<<"; }\n";
            out<<"std::size_t ssa_stores() { return "<<stats.stores<<"; }\n";
        } else {
            out<<"std::size_t ssa_schedule_groups() { return "<<graph.schedule_groups.size()<<"; }\n";
        }
        out<<"} // namespace solid_full\n";
        out.close();
        if (!out) throw std::runtime_error("failed writing generated source");
        std::cout<<"scalar source nodes="<<stats.nodes<<" arithmetic="<<stats.arithmetic
                 <<" inputs="<<stats.loads<<" constants="<<stats.constants
                 <<" output_additions="<<stats.stores<<" schedule_groups="<<(scheduled?graph.schedule_groups.size():0)<<'\n';
    } catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
