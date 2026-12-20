#include "../unified/frt_shell_potential.h"
#include "../unified/graph/scalar_codegen.h"
#include <fstream>
#include <iostream>

int main(int argc,char** argv) {
    using namespace fem::tensor_expression::detail;
    if (argc!=2) return 1;
    try {
        std::ofstream out(argv[1]);
        if (!out) throw std::runtime_error("cannot write source");
        out<<"#include \"shell_potential.h\"\n#include \"../unified/graph/rotation.h\"\n#include <cmath>\nnamespace shell_potential {\n";
        // External wrappers keep generated kernels separate from Eigen.
        auto emit=[&]<class D>(D,const char* name,bool accumulate=false,
                               fem::tensor_expression::Index symmetric_output=fem::tensor_expression::invalid_node) {
            const auto stats=emit_scalar_cpp(out,lower_scalar<D>(true),name,accumulate,false,false,symmetric_output);
            std::cout<<name<<" scalar_arithmetic="<<stats.arithmetic<<" matrix_arithmetic="<<stats.matrix_arithmetic
                     <<" triangular_products="<<stats.triangular_products<<'\n';
        };
        emit(unified_shell::rotation_kernel,"eval_rotation");
        emit(unified_shell::compatible_kernel,"eval_compatible");
        emit(unified_shell::geometric_kernel,"eval_geometric");
        emit(unified_shell::drilling_kernel,"eval_drilling");
        emit(unified_shell::drilling_hessian,"eval_drilling_hessian");
        emit(unified_shell::section_kernel,"eval_section");
        emit(unified_shell::material_assembly,"eval_assembly",true,1);
        out<<R"(
void rotation(const double* theta,double* R,double* dR,double* d2R) {
    eval_rotation(theta,R,dR,d2R);
}
void compatible(const double* y,const double* nr,const double* ns,const double* n,double* E,double* B) {
    eval_compatible(y,nr,ns,n,E,B);
}
void geometric(const double* nr,const double* ns,const double* n,const double* S,double* H) {
    const double y[8]={};
    eval_geometric(y,nr,ns,n,S,H);
}
void drilling(const double* y,const double* na,const double* nb,const double* n,double* gamma,double* gradient) {
    eval_drilling(y,na,nb,n,gamma,gradient);
}
void drilling_hessian(const double* na,const double* nb,const double* n,double* H) {
    const double y[12]={};
    eval_drilling_hessian(y,na,nb,n,H);
}
void section(const double* E,const double* C,double* energy,double* S) {
    eval_section(E,C,energy,S);
}
void assembly(const double* B,const double* C,const double* S,double w,double* f,double* K) {
    eval_assembly(B,C,S,&w,f,K);
}
}
)";
        out.close();
        if (!out) throw std::runtime_error("failed writing source");
    } catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
