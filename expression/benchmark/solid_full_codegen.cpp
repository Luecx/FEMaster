#include "../unified/hex8_full.h"
#include "../unified/graph/scalar_codegen.h"
#include <fstream>
#include <iostream>

int main(int argc,char** argv) {
    using namespace fem::tensor_expression::detail;
    if (argc!=2 && !(argc==3 && (std::string(argv[2])=="--scheduled" || std::string(argv[2])=="--hybrid" || std::string(argv[2])=="--hybrid-fused"))) {
        std::cerr<<"usage: solid_full_codegen <output.cpp> [--scheduled|--hybrid|--hybrid-fused]\n";return 1;
    }
    const bool scheduled=argc==3 && std::string(argv[2])=="--scheduled";
    const bool fused=argc==3 && std::string(argv[2])=="--hybrid-fused";
    const bool hybrid=fused || (argc==3 && std::string(argv[2])=="--hybrid");
    try {
        const auto graph=lower_scalar<decltype(unified_brick::full_definition)>(hybrid);
        std::ofstream out(argv[1]);
        if (!out) throw std::runtime_error("cannot write generated source");
        out<<"// Generated from unified_brick::full_definition. Do not edit.\n"
              "#include \"solid_full_unified.h\"\n#include <cmath>\n"
              "namespace solid_full {\n";
        const auto stats=emit_scalar_cpp(out,graph,"generated_add_ip",true,scheduled,fused);
        const std::string name=fused?"ssa_hybrid_fused":hybrid?"ssa_hybrid":scheduled?"ssa_scheduled":"ssa";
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
        if (fused) {
            if (stats.fused_epilogues!=1) throw std::runtime_error("expected one fused output product");
            out<<"std::size_t fused_epilogues() { return "<<stats.fused_epilogues<<"; }\n";
            out<<"std::size_t fused_scalar_arithmetic() { return "<<stats.arithmetic<<"; }\n";
            out<<"std::size_t fused_epilogue_arithmetic() { return "<<stats.epilogue_arithmetic<<"; }\n";
        } else if (hybrid) {
            out<<"std::size_t hybrid_products() { return "<<stats.matrix_products<<"; }\n";
            out<<"std::size_t hybrid_scalar_arithmetic() { return "<<stats.arithmetic<<"; }\n";
            out<<"std::size_t hybrid_matrix_arithmetic() { return "<<stats.matrix_arithmetic<<"; }\n";
        } else if (!scheduled) {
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
                 <<" output_additions="<<stats.stores<<" schedule_groups="<<(scheduled?graph.schedule_groups.size():0)
                 <<" matrix_products="<<stats.matrix_products<<" matrix_arithmetic="<<stats.matrix_arithmetic
                 <<" fused_epilogues="<<stats.fused_epilogues<<" epilogue_arithmetic="<<stats.epilogue_arithmetic<<'\n';
    } catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
