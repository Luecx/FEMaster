#include "../unified/hex8_potential.h"
#include "../unified/graph/scalar_codegen.h"
#include <fstream>
#include <iostream>

int main(int argc,char** argv) {
    using namespace fem::tensor_expression::detail;
    if (argc!=2) {std::cerr<<"usage: solid_potential_codegen output.cpp\n";return 1;}
    try {
        const auto kin=lower_scalar<decltype(unified_brick::potential_kinematics)>(true);
        const auto assembly=lower_scalar<decltype(unified_brick::potential_assembly)>(true);
        const auto symmetric_assembly=lower_scalar<decltype(unified_brick::potential_assembly_symmetric)>(true);
        const auto material=lower_scalar<decltype(unified_brick::nonlinear_material_potential)>();
        // Regression check of the automatically discovered geometric
        // stiffness pattern in the actual assembly graph.
        using A=decltype(unified_brick::potential_assembly);
        static constexpr auto plan=make_plan<A>();
        static constexpr auto sparse=make_sparse_plan<A>();
        std::vector<bool> geo_slots(sparse.slot_count);
        fem::tensor_expression::Index geo_nonzero=0,geo_distinct=0;
        for (fem::tensor_expression::Index i=0;i<plan.count;++i) {
            const auto id=plan.order[i];
            const auto& node=plan.graph.nodes[id];
            if (node.op!=fem::tensor_expression::Operation::symmetric || node.shape.size()!=576) continue;
            for (fem::tensor_expression::Index j=0;j<node.shape.size();++j) {
                const auto c=sparse.components[plan.offset[id]+j];
                if (c.fixed()) continue;
                ++geo_nonzero;
                if (!geo_slots[c.slot]) {geo_slots[c.slot]=true;++geo_distinct;}
            }
        }
        if (geo_nonzero!=192 || geo_distinct!=36)
            throw std::runtime_error("unexpected C3D8 geometric stiffness sparsity");
        std::ofstream out(argv[1]);
        if (!out) throw std::runtime_error("cannot write source");
        out<<"#include \"solid_potential.h\"\n#include <cmath>\n#include <iostream>\nnamespace solid_potential {\n";
        const auto k=emit_scalar_cpp(out,kin,"evaluate_kinematics");
        const auto a=emit_scalar_cpp(out,assembly,"evaluate_assembly",true);
        const auto t=emit_scalar_cpp(out,symmetric_assembly,"evaluate_assembly_symmetric",true,false,false,1);
        if (t.triangular_products!=1 || t.matrix_products!=2 || t.matrix_arithmetic!=4884)
            throw std::runtime_error("expected one triangular C3D8 material product");
        const auto m=emit_scalar_cpp(out,material,"evaluate_material_potential");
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
void add(const Case& c,const Kinematics& k,const Response& m,Force& f,Stiffness& K) {
    evaluate_assembly(k.G.data(),k.F.data(),k.B.data(),m.stress.data(),m.tangent.data(),
                      &k.omega,c.u.data(),f.data(),K.data());
}
void add_symmetric(const Case& c,const Kinematics& k,const Response& m,Force& f,Stiffness& K) {
    evaluate_assembly_symmetric(k.G.data(),k.F.data(),k.B.data(),m.stress.data(),m.tangent.data(),
                                &k.omega,c.u.data(),f.data(),K.data());
}
void graph_stats() {
)";
        out<<"    std::cout << \"kinematics_scalar_arithmetic="<<k.arithmetic
           <<" material_scalar_arithmetic="<<m.arithmetic
           <<" kinematics_dense_products="<<k.matrix_products
           <<" assembly_scalar_arithmetic="<<a.arithmetic
           <<" assembly_dense_products="<<a.matrix_products
           <<" assembly_matrix_arithmetic="<<a.matrix_arithmetic
           <<" geo_nonzero="<<geo_nonzero<<" geo_distinct="<<geo_distinct<<"\\n\";\n"
           <<"    std::cout << \"symmetric_assembly_scalar_arithmetic="<<t.arithmetic
           <<" symmetric_assembly_dense_products="<<t.matrix_products
           <<" triangular_products="<<t.triangular_products
           <<" symmetric_assembly_matrix_arithmetic="<<t.matrix_arithmetic
           <<" symmetric_output_stores="<<t.stores<<"\\n\";\n"
           <<"}\n} // namespace solid_potential\n";
        out.close();
        if (!out) throw std::runtime_error("cannot write source");
        std::cout<<"kinematics arithmetic="<<k.arithmetic<<" assembly arithmetic="<<a.arithmetic
                 <<" matrix products="<<a.matrix_products<<" matrix arithmetic="<<a.matrix_arithmetic<<'\n';
    } catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
