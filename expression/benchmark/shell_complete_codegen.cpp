#include "../unified/frt_shell_complete.h"
#include "../unified/graph/blocked_codegen.h"
#include <fstream>
#include <iostream>

int main(int argc,char** argv) {
    using namespace fem::tensor_expression::detail;
    namespace shell=unified_shell::complete;
    if(argc!=2)return 1;
    try {
        std::ofstream out(argv[1]);
        if(!out)throw std::runtime_error("cannot write source");
        out<<"#include \"shell_complete.h\"\n#include \"../unified/graph/rotation.h\"\n#include <cmath>\nnamespace shell_potential {\n";
        auto emit=[&]<class D>(D,const char* name) {
            auto program=lower_scalar_offline<D>(true);
            auto stats=emit_scalar_cpp(out,program,name,false,false,false,fem::tensor_expression::invalid_node,true);
            std::cout<<name<<" scalar_arithmetic="<<stats.arithmetic<<" matrix_arithmetic="<<stats.matrix_arithmetic
                     <<" triangular_products="<<stats.triangular_products<<std::endl;
        };
        emit(shell::shape_kernel,"complete_shapes");
        emit(shell::reference_director,"complete_director");
        emit(shell::reference_point,"complete_reference");
        auto full=lower_scalar_offline<decltype(shell::element)>(false);
        auto stats=emit_blocked_scalar_cpp(out,full,"complete_element");
        std::cout<<"complete_element scalar_arithmetic="<<stats.arithmetic<<std::endl;
#ifdef FEM_SHELL_EAS
        emit(shell::eas_local,"eas_local");
        auto eas=lower_scalar_offline<decltype(shell::eas_element)>(false);
        auto eas_stats=emit_blocked_scalar_cpp(out,eas,"eas_element");
        std::cout<<"eas_element scalar_arithmetic="<<eas_stats.arithmetic<<std::endl;
#endif
        out<<"}\n";
        out.close();
        if(!out)throw std::runtime_error("failed writing source");
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
