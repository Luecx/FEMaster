#include "../../elements/shell/frt_shell_complete.h"
#include "../../graph/codegen/compile_source.h"
#include <fstream>
#include <iostream>

int main(int argc,char** argv) {
    using namespace fem::tensor_expression::detail;
    namespace shell=unified_shell::complete;
    if(argc!=2)return 1;
    try {
        std::ofstream out(argv[1]);
        if(!out)throw std::runtime_error("cannot write source");
        out<<"#include \"kernels.h\"\n#include \"../../graph/rotation.h\"\n#include <cmath>\nnamespace shell_potential {\n";
        auto emit=[&](auto definition,const char* name) {
            auto stats=compile_source(definition,out,name,false,fem::tensor_expression::invalid_node,true);
            std::cout<<name<<" scalar_arithmetic="<<stats.arithmetic<<" matrix_arithmetic="<<stats.matrix_arithmetic
                     <<" triangular_products="<<stats.triangular_products<<std::endl;
        };
        using namespace fem::tensor_expression;
        // The reference uses the same analytic SO(3) primitive, but its
        // strain and energy/tangent calculations are independently assembled.
        emit([](Graph& g) {
            auto theta=g.variable<3>();
            auto R=rotation_matrix(theta);
            auto dR=derivative(R,theta);
            return outputs(R,dR,derivative(dR,theta));
        },"rotation");
        emit(shell::shape_kernel,"complete_shapes");
        emit(shell::reference_director,"complete_director");
        emit(shell::reference_point,"complete_reference");
        emit(shell::element,"complete_element");
        emit(shell::eas_local,"eas_local");
        emit(shell::eas_element,"eas_element");
        out<<"}\n";
        out.close();
        if(!out)throw std::runtime_error("failed writing source");
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
