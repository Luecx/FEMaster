#pragma once

using fem::kinematics::KinematicQuantity;
using fem::kinematics::NodalRotation;
using fem::kinematics::ShellNodalKinematics;
using fem::kinematics::ShellStrain;
using fem::kinematics::ShellStrainReference;
using fem::kinematics::DrillingStrain;

QuantityReference prepare_quantity(const Case& c) {
    std::array<ShellStrainReference<4>,8> raw;
    for (int p=0;p<8;++p) {
        const auto& pt=c.points[p];
        raw[p]=fem::kinematics::compatible_shell_reference<4>(
            pt.n,pt.nr,pt.ns,c.X.transpose(),c.D.transpose());
    }
    QuantityReference out;
    // The four MITC4 edge values only require one scalar per tying point.
    // Deskew in each tying point's own reference coordinate system.
    for (int j=0;j<4;++j) {
        const int row = j<2 ? 6 : 7;
        out.tying[j].set_zero();
        out.tying[j].add_transformed(c.points[4+j].deskew.row(row),raw[4+j]);
    }
    for (int ip=0;ip<4;++ip) {
        const auto& p=c.points[ip];
        out.compatible[ip].set_zero();
        M8 A=p.local;
        A.bottomRows<2>().setZero();
        out.compatible[ip].add_transformed(A,raw[ip]);
        out.combined[ip]=out.compatible[ip];
        const double t[4]={0.5*(1-p.s),0.5*(1+p.s),0.5*(1-p.r),0.5*(1+p.r)};
        for (int j=0;j<4;++j) {
            out.shear_weights[ip].col(j)=t[j]*p.local.block<2,1>(6,j<2?6:7);
            fem::StaticMatrix<8,1> w=fem::StaticMatrix<8,1>::Zero();
            w.tail<2>()=out.shear_weights[ip].col(j);
            out.combined[ip].add_transformed(w,out.tying[j]);
        }
    }
    return out;
}

// Also exercise the actual kinematic quantities individually, not just
// the integrated energy/residual. Verify Hessian directional derivatives
// of every final physical generalized strain against centered differences.
template<bool Combined>
void evaluate_quantities(const Case& c, const V24& q, Result& out,
                         std::array<KinematicQuantity<8,24>,4>* trace=nullptr) {
    fem::StaticMatrix<3,4> x=c.X.transpose();
    std::array<NodalRotation,4> rotations;
    for (int a=0;a<4;++a) {
        x.col(a)+=q.segment<3>(6*a);
        rotations[a]=NodalRotation(q.segment<3>(6*a+3));
    }
    ShellNodalKinematics<4> nodes(x,c.D.transpose(),rotations);
    const auto& ref=c.quantity;
    std::array<KinematicQuantity<1,24>,4> tying;
    if constexpr (!Combined)
        for (int j=0;j<4;++j)
            tying[j]=ShellStrain<4,1>(nodes,ref.tying[j]);

    out.f.setZero();out.energy=0.;
    fem::StaticMatrix<24,24> K=fem::StaticMatrix<24,24>::Zero();
    for (int ip=0;ip<4;++ip) {
        const auto& p=c.points[ip];
        ShellStrain<4> e(nodes,Combined?ref.combined[ip]:ref.compatible[ip],Combined?8:6);
        if constexpr (!Combined)
            for (int j=0;j<4;++j)
                for (int k=0;k<2;++k)
                    e.add_component(6+k,ref.shear_weights[ip](k,j),tying[j]);
        if (trace) (*trace)[ip]=e;

        out.E[ip]=e.value;out.B[ip]=e.jacobian;
        const V8 stress=c.C*e.value;
        out.energy+=0.5*p.w*e.value.dot(stress);
        out.f.noalias()+=p.w*e.jacobian.transpose()*stress;
        K.noalias()+=p.w*e.jacobian.transpose()*c.C*e.jacobian;
        e.add_weighted_hessian(K,p.w*stress);

        const DrillingStrain<4> drill(x,rotations,p.n,p.na,p.nb,p.basis);
        const double kd=p.w*1e-5*std::abs(c.C(2,2));
        const double g=drill.value(0);
        out.energy+=0.5*kd*g*g;
        out.f.noalias()+=kd*g*drill.jacobian.transpose();
        K.noalias()+=kd*drill.jacobian.transpose()*drill.jacobian;
        K.noalias()+=kd*g*drill.hessian[0];
    }
    out.K=K;
}
void evaluate_quantity_tying(const Case& c,const V24& q,Result& out) {
    evaluate_quantities<false>(c,q,out);
}
void evaluate_quantity_combined(const Case& c,const V24& q,Result& out) {
    evaluate_quantities<true>(c,q,out);
}
