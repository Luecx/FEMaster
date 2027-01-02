#include "bridge.h"
#include "native_generated.h"
#include <Eigen/LU>

using namespace fem;
using Shell = fem::model::FRTShellS4;
template<int R,int C> using Row = Eigen::Matrix<double,R,C,Eigen::RowMajor>;

void* native_prepare(const double* X,const double* D,const double* C,const NativePoint* points) {
    auto* shell = new Shell;
    shell->ref.X = Eigen::Map<const Row<4,3>>(X);
    shell->ref.d0 = Eigen::Map<const Row<4,3>>(D);
    shell->constitutive = Eigen::Map<const Row<8,8>>(C);
    shell->node_ids = {0,1,2,3};
    for (int i=0;i<8;++i) {
        const auto& g=points[i];
        Shell::ReferencePoint p;
        p.r=g.r;p.s=g.s;p.w=1.;p.detJ=g.w;
        p.basis=Eigen::Map<const Row<3,3>>(g.basis);
        p.invJ=Eigen::Map<const Row<2,2>>(g.invJ);
        p.J=p.invJ.inverse();
        p.shape=Eigen::Map<const Vec4>(g.n);
        p.shape_rs.col(0)=Eigen::Map<const Vec4>(g.nr);
        p.shape_rs.col(1)=Eigen::Map<const Vec4>(g.ns);
        p.shape_ab.col(0)=Eigen::Map<const Vec4>(g.na);
        p.shape_ab.col(1)=Eigen::Map<const Vec4>(g.nb);
        p.X_rs=shell->ref.X.transpose()*p.shape_rs;
        p.X_ab=shell->ref.X.transpose()*p.shape_ab;
        p.D=shell->ref.d0.transpose()*p.shape;
        p.D_rs=shell->ref.d0.transpose()*p.shape_rs;
        p.D_ab=shell->ref.d0.transpose()*p.shape_ab;
        p.drill_stiffness_base=Shell::drill_scale*std::abs(shell->constitutive(2,2));
        if(i<4) shell->ref.ip_points.push_back(p);
        else shell->ref.tying_points.push_back(p);
    }
    return shell;
}

void native_destroy(void* ptr) {delete static_cast<Shell*>(ptr);}

void native_evaluate(const void* ptr,const double* q,double* E,double* B,double* f,double* K) {
    const auto& shell=*static_cast<const Shell*>(ptr);
    const fem::model::Field field{fem::model::FieldDomain::NODE,q};
    const auto state=shell.current_state_from_displacement(field);
    auto data=shell.init_evaluation(state,nullptr,true,true,true,true,false);
    Shell::Vec6N force;
    Shell::Mat6N material,geometric,complete;
    shell.assemble_internal_force(data,force);
    shell.assemble_material_stiffness(data,material);
    shell.assemble_geometric_stiffness(data,geometric);
    complete=material+geometric;
    shell.assemble_drill_stabilization(data,&complete,&force);
    for(int ip=0;ip<4;++ip) {
        Eigen::Map<Vec8>(E+8*ip)=data.ip_strain[ip];
        Eigen::Map<Row<8,24>>(B+8*24*ip)=data.ip_B[ip];
    }
    Eigen::Map<Shell::Vec6N> force_map(f); force_map=force;
    Eigen::Map<Row<24,24>> tangent_map(K); tangent_map=complete;
}
