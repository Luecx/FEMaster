#include "../../elements/solid/potential/potential_kinematics.h"
#include "../../elements/solid/potential/potential_assembly.h"
#include "../../elements/solid/potential/nonlinear_material.h"
#include "../../graph/codegen/compile_source.h"
#include <fstream>
#include <iostream>

int main(int argc,char** argv) {
    using namespace fem::tensor_expression::detail;
    if (argc!=2) {std::cerr<<"usage: solid_potential_codegen output.cpp\n";return 1;}
    try {
        std::ofstream out(argv[1]);
        if (!out) throw std::runtime_error("cannot write source");
        out<<"#include \"kernels.h\"\n#include <cmath>\n#include <iostream>\nnamespace solid_potential {\n";
        const auto k=compile_source<decltype(unified_brick::potential_kinematics)>(out,"evaluate_kinematics");
        const auto t=compile_source<decltype(unified_brick::potential_assembly)>(out,"evaluate_assembly_symmetric",true,1);
        if(t.triangular_products!=1 || t.matrix_products!=2 || t.matrix_arithmetic!=4884)
            throw std::runtime_error("expected one triangular C3D8 material product");
        const auto m=compile_source<decltype(unified_brick::nonlinear_material_potential)>(out,"evaluate_material_potential");
        out<<R"(
Response evaluate_material(const Strain& E,const solid_full::Material& C0,double beta) {
    Response result;
    evaluate_material_potential(E.data(),C0.data(),&beta,&result.energy,
                                result.stress.data(),result.tangent.data());
    return result;
}
void kinematics(const Case& c,const std::array<double,3>& xi,double w,Kinematics& k) {
    evaluate_kinematics(c.X.data(),c.u.data(),xi.data(),&w,
                        k.E.data(),k.G.data(),k.F.data(),k.B.data(),&k.omega);
}
void add_symmetric(const Case& c,const Kinematics& k,const Response& m,Force& f,Stiffness& K) {
    evaluate_assembly_symmetric(k.G.data(),k.F.data(),k.B.data(),m.stress.data(),m.tangent.data(),
                                &k.omega,c.u.data(),f.data(),K.data());
}
void graph_stats() {
)";
        out<<"    std::cout << \"kinematics_scalar_arithmetic="<<k.arithmetic
           <<" material_scalar_arithmetic="<<m.arithmetic
           <<" assembly_scalar_arithmetic="<<t.arithmetic
           <<" assembly_dense_products="<<t.matrix_products
           <<" triangular_products="<<t.triangular_products
           <<" assembly_matrix_arithmetic="<<t.matrix_arithmetic
           <<"\\n\";\n}\n} // namespace solid_potential\n";
        out.close();
        if (!out) throw std::runtime_error("cannot write source");

    } catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
