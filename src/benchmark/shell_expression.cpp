// Standalone full-element kinematics/tangent benchmark for MITC4FRT.
// No changes to production element evaluation or material state.
#include "../model/shell/frt_shell_s4.h"
#include "../math/so3.h"
#include "../../expression/examples/frt_shell4.h"
#include "../../expression/compiler/quadratic.h"
#include "../../expression/compiler/pullback.h"
#include "../../expression/nodes/rotation.h"
#include "../../expression/compiler/differential.h"
#include "../../expression/compiler/mapped.h"
#include "../../expression/compiler/linear.h"
#include "../../expression/examples/frt_scalar.h"
#include "../../expression/examples/frt_all_ip.h"
#include "../../expression/examples/frt_structured.h"
#include <Eigen/Dense>
#include <array>
#include <vector>
#include <chrono>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <memory>
#include <limits>
#include <type_traits>

int benchmark_shell_graphs();
namespace {
namespace ex=fem::expression;
using namespace fem;
using Shell=model::FRTShell<4>;
using Element=model::FRTShellS4;
using Vec8=Shell::Vec8;
using Vec24=Shell::Vec6N;
using Mat24=Shell::Mat6N;
using Mat824=Shell::Mat8x6N;
using Mat8=Shell::Mat8;
using Mat43=Shell::MatN3;
using Point=Shell::ReferencePoint;
using Rotation=Shell::RotationDerivatives;
constexpr std::size_t cases_count=16,repeats=7;
static_assert(std::is_same_v<Precision,double>,"benchmark needs FP64");
template<int M> using Quad=Eigen::Matrix<double,M,M>;
template<int M> using Rows=Eigen::Matrix<double,M,3,Eigen::RowMajor>;

struct Result {
    std::vector<Vec8> E;
    std::vector<Mat824> B;
    Mat24 material, geometric, drilling, tangent;
    Vec24 force, drill_force;
    explicit Result(std::size_t n):E(n),B(n){}
};
constexpr std::size_t nip=4,ntie=4;
struct ReferenceKernel {
    std::array<std::array<Quad<8>,8>,nip> H;
    std::array<Vec8,nip> offset;
    std::array<Quad<12>,nip> drill;
};
// Store only the pointwise linear reference maps, not quadratic operators.
// Sixteen coefficients per in-plane map would be redundant; the full small
// matrices are used here for clarity. This is additional to native geometry.
struct CompactReference {
    std::array<Mat8,ntie> deskew;
    std::array<Mat8,nip> local;
};
struct Case {
    Element element{0,std::array<Index,4>{0,1,2,3}};
    Vec24 q;
    Mat8 C;
    std::unique_ptr<ReferenceKernel> expression;
    std::unique_ptr<CompactReference> compact;
};
template<class D> auto vector_tensor(const Eigen::MatrixBase<D>& v){
    ex::Tensor<ex::Shape<D::RowsAtCompileTime>> out;
    for(int i=0;i<v.rows();++i)out[i]=v(i);
    return out;
}
template<int M,class T> Quad<M> matrix_tensor(const T& t){
    return Eigen::Map<const Eigen::Matrix<double,M,M,Eigen::RowMajor>>(t.values.data());
}
using Raw=std::array<Quad<8>,8>;
Raw raw_coefficients(const Point& p){
    namespace f=frt_expression::compatible;
    f::Kernel k;
    k.bind(f::nr,vector_tensor(p.shape_rs.col(0)));
    k.bind(f::ns,vector_tensor(p.shape_rs.col(1)));
    k.bind(f::n,vector_tensor(p.shape));
    Raw raw;
    for(int m=0;m<8;++m){
        ex::Tensor<ex::Shape<8>> w; w[m]=1.0;
        k.bind(f::weights,w); k.evaluate_local<false>();
        raw[m]=matrix_tensor<8>(k.get_unrolled(f::H));
    }
    return raw;
}
Quad<12> drilling_coefficients(const Point& p){
    namespace f=frt_expression::drilling;
    f::Kernel k;
    k.bind(f::na,vector_tensor(p.shape_ab.col(0)));
    k.bind(f::nb,vector_tensor(p.shape_ab.col(1)));
    k.bind(f::n,vector_tensor(p.shape));
    k.evaluate_local<false>();
    return matrix_tensor<12>(k.get_unrolled(f::H));
}
template<int M> double value(const Quad<M>& h,const Rows<M>& y){
    return 0.5*(y.array()*(h*y).array()).sum();
}
// The native reference maps are configuration-independent and linear.
// Push the symbolic quadratic coefficients through exactly the same maps
// used by the existing element (deskew at tying points, MITC, local basis).
ReferenceKernel compile_reference(const Shell& e){
    const auto& ref=e.reference_data();
    const auto count=ref.ip_points.size();
    if(count!=nip||ref.tying_points.size()!=ntie)throw std::runtime_error("unexpected MITC4 quadrature");
    ReferenceKernel out;
    std::array<Raw,ntie> tie;
    for(std::size_t j=0;j<ntie;++j)tie[j]=raw_coefficients(ref.tying_points[j]);
    std::vector<Vec8> samples(tie.size());
    Shell::EvaluationData data;
    data.tying_strain_nat=Shell::Span<Vec8>(samples);
    std::vector<Mat8> deskew;
    for(const auto& p:ref.tying_points)deskew.push_back(e.director_deskew_natural_transform(p));
    Rows<8> y0; y0.template topRows<4>()=ref.X;y0.template bottomRows<4>()=ref.d0;
    for(std::size_t ip=0;ip<count;++ip){
        const auto& p=ref.ip_points[ip];
        const auto raw=raw_coefficients(p);
        for(int a=0;a<8;++a)for(int b=0;b<8;++b){
            for(std::size_t j=0;j<tie.size();++j){
                Vec8 v;for(int m=0;m<8;++m)v(m)=tie[j][m](a,b);
                samples[j]=deskew[j]*v;
            }
            Vec8 v;for(int m=0;m<8;++m)v(m)=raw[m](a,b);
            e.apply_mitc_natural(data,p,v,nullptr);
            e.transform_strain_to_local(p,v,nullptr);
            for(int m=0;m<8;++m)out.H[ip][m](a,b)=v(m);
        }
        for(int m=0;m<8;++m)out.offset[ip](m)=value<8>(out.H[ip][m],y0);
        out.drill[ip]=drilling_coefficients(p);
    }
    return out;
}
// Generic linear transformation of a set of quadratic coefficients. All
// operations are on small symmetric coefficient matrices, not on element DOFs.
template<int M> using Forms=std::array<Quad<M>,8>;
template<int M> Forms<M> transform_forms(const Mat8& T,const Forms<M>& h){
    return ex::linear_map<M,8,8>(T,h);
}
CompactReference compact_reference(const Shell& e){
    CompactReference out;
    const auto& ref=e.reference_data();
    for(std::size_t j=0;j<ntie;++j)
        out.deskew[j]=e.director_deskew_natural_transform(ref.tying_points[j]);
    // Obtain the exact native linear map by applying it to unit vectors.
    for(std::size_t ip=0;ip<nip;++ip)
        for(int j=0;j<8;++j){
            Vec8 v=Vec8::Unit(j);
            e.transform_strain_to_local(ref.ip_points[ip],v,nullptr);
            out.local[ip].col(j)=v;
        }
    return out;
}
// Unlike the original coefficient-by-coefficient MITC mapping, transform
// entire quadratic forms. This uses the same MITC4 linear interpolation as
// the production element. All arrays are fixed-size, no heap allocations.
template<class RawFn,class DrillFn> void prepare_forms(const Shell& e,const CompactReference& maps,ReferenceKernel& out,RawFn raw,DrillFn drill){
    const auto& ref=e.reference_data();
    std::array<Raw,ntie> tie;
    for(std::size_t j=0;j<ntie;++j)
        tie[j]=transform_forms<8>(maps.deskew[j],raw(ref.tying_points[j]));
    Rows<8> y0;y0.template topRows<4>()=ref.X;y0.template bottomRows<4>()=ref.d0;
    for(std::size_t ip=0;ip<nip;++ip){
        const auto& p=ref.ip_points[ip];
        auto h=raw(p);
        h[6]=0.5*((1.0-p.s)*tie[0][6]+(1.0+p.s)*tie[1][6]);
        h[7]=0.5*((1.0-p.r)*tie[2][7]+(1.0+p.r)*tie[3][7]);
        out.H[ip]=transform_forms<8>(maps.local[ip],h);
        for(int m=0;m<8;++m)out.offset[ip](m)=value<8>(out.H[ip][m],y0);
        out.drill[ip]=drill(p);
    }
}
void prepare_reference(const Shell& e,const CompactReference& maps,ReferenceKernel& out){
    prepare_forms(e,maps,out,raw_coefficients,drilling_coefficients);
}
// Same mathematical expressions; the compiler proves the homogeneous
// quadratic property and generates all independent Hessians in one pass.
Raw generic_raw(const Point& p){
    namespace f=frt_expression::compatible;
    auto k=ex::compile_quadratic(f::strain,f::y,f::nr,f::ns,f::n);
    k.bind(f::nr,vector_tensor(p.shape_rs.col(0)));
    k.bind(f::ns,vector_tensor(p.shape_rs.col(1)));
    k.bind(f::n,vector_tensor(p.shape));
    Raw out;k.evaluate(out);return out;
}
Quad<12> generic_drill(const Point& p){
    namespace f=frt_expression::drilling;
    auto k=ex::compile_quadratic(f::gamma,f::y,f::na,f::nb,f::n);
    k.bind(f::na,vector_tensor(p.shape_ab.col(0)));
    k.bind(f::nb,vector_tensor(p.shape_ab.col(1)));
    k.bind(f::n,vector_tensor(p.shape));
    std::array<Quad<12>,1> out;k.evaluate(out);return out[0];
}
// The element describes the function and its independent variable only.
// The compiler selects the certified homogeneous quadratic backend.
Raw automatic_raw(const Point& p){
    namespace f=frt_expression::compatible;
    auto k=ex::compile(ex::inputs(f::nr,f::ns,f::n),ex::outputs(f::strain),ex::wrt(f::y));
    k.bind(f::nr,vector_tensor(p.shape_rs.col(0)));
    k.bind(f::ns,vector_tensor(p.shape_rs.col(1)));
    k.bind(f::n,vector_tensor(p.shape));
    Raw out;k.coefficients(out);return out;
}
Quad<12> automatic_drill(const Point& p){
    namespace f=frt_expression::drilling;
    auto k=ex::compile(ex::inputs(f::na,f::nb,f::n),ex::outputs(f::gamma),ex::wrt(f::y));
    k.bind(f::na,vector_tensor(p.shape_ab.col(0)));
    k.bind(f::nb,vector_tensor(p.shape_ab.col(1)));
    k.bind(f::n,vector_tensor(p.shape));
    std::array<Quad<12>,1> out;k.coefficients(out);return out[0];
}
void init(Case& c,std::size_t i){
    auto ref=std::make_unique<Shell::ReferenceData>();
    constexpr double r[4]={-1,1,1,-1},s[4]={-1,-1,1,1};
    for(int a=0;a<4;++a){
        ref->X.row(a)<<1.1*r[a]+0.12*s[a]+0.025*i*r[a]*s[a],
                        0.85*s[a]+0.04*r[a],
                        (i%4==0?0.0:0.035*double(i%4)*r[a]*s[a]);
    }
    // Same director initialization and cached reference geometry as production.
    ref->d0=c.element.init_reference_directors(ref->X);
    c.element.reference_data_=std::move(ref);
    auto& p=*c.element.reference_data_;
    const auto& scheme=c.element.integration_scheme();
    for(Index j=0;j<scheme.count();++j){
        auto x=scheme.get_point(j);
        p.ip_points.push_back(c.element.make_reference_point(x.r,x.s,x.w));
        p.area+=x.w*p.ip_points.back().detJ;
    }
    for(const auto& t:c.element.tying_point_coordinates())
        p.tying_points.push_back(c.element.make_reference_point(t(0),t(1),0));
    // Positive-definite linear generalized section, identical for both paths.
    Mat8 L=Mat8::Identity();
    for(int a=0;a<8;++a){
        L(a,a)=0.7+0.12*a;
        for(int b=0;b<a;++b)L(a,b)=0.035*std::sin(a+2*b+0.1*i);
    }
    c.C=L*L.transpose();
    c.q.setZero();
    for(int a=0;a<4;++a)for(int d=0;d<6;++d){
        double amplitude=i==0?0.0:i==1?1e-8:i==2?1e-4:i==3?0.01:i==15?1.2:0.08+0.035*i;
        c.q(6*a+d)=amplitude*std::sin(0.7*i+1.3*a+0.9*d)*(d<3?0.35:1.0);
    }
    // Finite rigid rotation + translation, including the drilling mode.
    if(i==4){
        Vec3 theta;theta<<0.32,-0.47,0.28;
        const Mat3 R=math::so3::rotation_matrix(theta);
        for(int a=0;a<4;++a){
            c.q.template segment<3>(6*a)=(R-Mat3::Identity())*p.X.row(a).transpose()+Vec3::Constant(0.13);
            c.q.template segment<3>(6*a+3)=theta;
        }
    }
    // Cache allocation is controlled by benchmark mode, not by element initialization.
}
struct State {
    Shell::CurrentState state;
    std::array<Rotation,4> rotations;
};
State state_at(const Case& c,const Vec24& q){
    State out;
    const auto& ref=c.element.reference_data();
    for(int a=0;a<4;++a){
        out.state.x.row(a)=ref.X.row(a)+q.template segment<3>(6*a).transpose();
        Vec3 theta=q.template segment<3>(6*a+3);
        out.state.theta.row(a)=theta.transpose();
        auto& r=out.rotations[a];
        math::so3::rotation_matrix_second_derivatives(theta,r.value,r.d1,r.d2);
        out.state.d.row(a)=(r.value*ref.d0.row(a).transpose()).transpose();
    }
    return out;
}
struct NativeWorkspace {
    std::vector<Vec8> tying_E, resultants, weights;
    std::vector<Mat824> tying_B;
    std::vector<Mat8> tangent;
    std::vector<Precision> drill;
    NativeWorkspace(std::size_t n,std::size_t t):tying_E(t),resultants(n),weights(t),tying_B(t),tangent(n),drill(n){}
    void run(const Case& c,const Vec24& q,Result& out){
        const Shell& e=c.element;
        const auto& ref=e.reference_data();
        const auto state=state_at(c,q);
        Shell::EvaluationData data;
        data.state=state.state;data.rotations=&state.rotations;
        data.with_strain=data.with_B=data.with_G=data.with_resultants=true;
        data.tying_strain_nat=Shell::Span<Vec8>(tying_E);
        data.tying_B_nat=Shell::Span<Mat824>(tying_B);
        data.ip_strain=Shell::Span<Vec8>(out.E);
        data.ip_B=Shell::Span<Mat824>(out.B);
        data.ip_resultants=Shell::Span<Vec8>(resultants);
        data.ip_tangent=Shell::Span<Mat8>(tangent);
        data.ip_drill_stiffness=Shell::Span<Precision>(drill);
        data.geometric_tying_weights=Shell::Span<Vec8>(weights);
        for(std::size_t t=0;t<ref.tying_points.size();++t){
            const auto& p=ref.tying_points[t];
            e.compute_natural_strain(data,p,tying_E[t],&tying_B[t]);
            const Mat8 T=e.director_deskew_natural_transform(p);
            tying_E[t]=T*tying_E[t];tying_B[t]=T*tying_B[t];
        }
        for(std::size_t ip=0;ip<ref.ip_points.size();++ip){
            const auto& p=ref.ip_points[ip];
            e.compute_natural_strain(data,p,out.E[ip],&out.B[ip]);
            e.apply_mitc_natural(data,p,out.E[ip],&out.B[ip]);
            e.transform_strain_to_local(p,out.E[ip],&out.B[ip]);
            resultants[ip]=c.C*out.E[ip];tangent[ip]=c.C;
            drill[ip]=Shell::drill_scale*std::abs(c.C(2,2));
        }
        e.assemble_material_stiffness(data,out.material);
        e.assemble_geometric_stiffness(data,out.geometric);
        e.assemble_internal_force(data,out.force);
        out.drilling.setZero();out.drill_force.setZero();
        e.assemble_drill_stabilization(data,&out.drilling,&out.drill_force);
        out.force+=out.drill_force;
        out.tangent=out.material+out.geometric+out.drilling;
    }
};
// Generic pullback of a Cartesian quadratic form through independently
// rotated nodal vector fields. The first field is translation, subsequent
// fields are R_i times fixed vectors. All nonlinear derivatives are local
// to one node. No dense element-sized map or third-order tensor is needed.
template<int Fields> struct NodalMap {
    static constexpr int M=4*Fields;
    Rows<M> y;
    std::array<Mat3,M> J;
    std::array<Vec3,M> reference;
    const std::array<Rotation,4>& rotations;
    explicit NodalMap(const State& s):rotations(s.rotations){
        y.template topRows<4>()=s.state.x;
        for(int a=0;a<4;++a)J[a].setIdentity();
    }
    template<class V> void rotated(int field,int node,const V& v){
        int i=4*field+node;reference[i]=v;
        const auto& r=rotations[node];
        y.row(i)=(r.value*v).transpose();
        for(int d=0;d<3;++d)J[i].col(d)=r.d1[d]*v;
    }
    static int base(int i){return 6*(i%4)+(i<4?0:3);}
    Vec24 gradient(const Rows<M>& g) const {
        Vec24 out=Vec24::Zero();
        for(int i=0;i<M;++i){
            if(i<4)out.template segment<3>(base(i))+=g.row(i).transpose();
            else out.template segment<3>(base(i)).noalias()+=J[i].transpose()*g.row(i).transpose();
        }
        return out;
    }
    void add_hessian(const Quad<M>& H,const Rows<M>& g,Mat24& k,double scale=1.0)const{
        for(int i=0;i<M;++i)for(int j=0;j<M;++j){
            const double w=scale*H(i,j);
            if(w==0.0)continue;
            auto block=k.template block<3,3>(base(i),base(j));
            if(i<4 && j<4)block.diagonal().array()+=w;
            else if(i<4)block.noalias()+=w*J[j];
            else if(j<4)block.noalias()+=w*J[i].transpose();
            else block.noalias()+=w*J[i].transpose()*J[j];
        }
        // Full second-order chain rule: gradient wrt rotated vectors contracted
        // with their local second SO(3) derivatives (not an affine approximation).
        for(int i=4;i<M;++i){
            const auto& r=rotations[i%4];
            auto block=k.template block<3,3>(base(i),base(i));
            const Vec3 v=reference[i],w=scale*g.row(i).transpose();
            for(int a=0;a<3;++a)for(int b=0;b<3;++b)
                block(a,b)+=w.dot(r.d2[a][b]*v);
        }
    }
};
template<int Fields> struct GenericMap : ex::BlockPullback<4*Fields,24> {
    using Base=ex::BlockPullback<4*Fields,24>;
    const std::array<Rotation,4>& rotations;
    explicit GenericMap(const State& s):rotations(s.rotations){
        for(int a=0;a<4;++a)this->identity(a,6*a,s.state.x.row(a).transpose());
    }
    template<class V> void rotated(int field,int node,const V& v){
        this->nonlinear(4*field+node,6*node+3,ex::RotatedVector(rotations[node],v));
    }
};
template<template<int> class Map=NodalMap>
void expression_run(const Case& c,const Vec24& q,Result& out,const ReferenceKernel& compiled){
    const auto state=state_at(c,q);
    const auto& ref=c.element.reference_data();
    Map<2> map(state);
    for(int a=0;a<4;++a)map.rotated(1,a,ref.d0.row(a).transpose());
    Quad<8> total=Quad<8>::Zero();
    out.material.setZero();out.geometric.setZero();out.force.setZero();
    out.drilling.setZero();out.drill_force.setZero();
    for(std::size_t ip=0;ip<ref.ip_points.size();++ip){
        const auto& point=ref.ip_points[ip];
        const double w=point.w*point.detJ;
        const auto& H=compiled.H[ip];
        auto& E=out.E[ip];auto& B=out.B[ip];
        for(int m=0;m<8;++m){
            const Rows<8> g=H[m]*map.y;
            E(m)=0.5*(map.y.array()*g.array()).sum()-compiled.offset[ip](m);
            B.row(m)=map.gradient(g).transpose();
        }
        const Vec8 S=c.C*E;
        out.force.noalias()+=w*B.transpose()*S;
        out.material.noalias()+=w*B.transpose()*c.C*B;
        for(int m=0;m<8;++m)total.noalias()+=w*S(m)*H[m];
        Map<3> drill(state);
        for(int a=0;a<4;++a){
            drill.rotated(1,a,point.basis.col(0));
            drill.rotated(2,a,point.basis.col(1));
        }
        const auto& Hd=compiled.drill[ip];
        const Rows<12> g=Hd*drill.y;
        const double gamma=0.5*(drill.y.array()*g.array()).sum();
        const Vec24 Bd=drill.gradient(g);
        const double kd=w*Shell::drill_scale*std::abs(c.C(2,2));
        out.drill_force.noalias()+=kd*gamma*Bd;
        out.drilling.noalias()+=kd*Bd*Bd.transpose();
        drill.add_hessian(Hd,g,out.drilling,kd*gamma);
    }
    const Rows<8> g=total*map.y;
    map.add_hessian(total,g,out.geometric);
    out.geometric=(0.5*(out.geometric+out.geometric.transpose())).eval();
    out.force+=out.drill_force;
    out.tangent=out.material+out.geometric+out.drilling;
}
// Only the mathematical fields and potentials are specified here.
// The compiler constructs their derivative map; no element-level J/H chain rule.
struct FieldContext {
    const State& s;
    Vec3 position(int n)const{return s.state.x.row(n).transpose();}
    const Rotation& rotation(int n)const{return s.rotations[n];}
    int dof(int n,int offset)const{return 6*n+offset;}
};
void automatic_run(const Case& c,const Vec24& q,Result& out,const ReferenceKernel& compiled){
    const auto state=state_at(c,q);
    const auto& ref=c.element.reference_data();
    const FieldContext context{state};
    const auto x=ex::position_field();
    const auto d=ex::rotate_field([&](int n){return ref.d0.row(n).transpose();});
    const auto map=ex::compile<4,24>(ex::concatenate_fields(x,d),context);
    Quad<8> total=Quad<8>::Zero();
    out.material.setZero();out.geometric.setZero();out.force.setZero();
    out.drilling.setZero();out.drill_force.setZero();
    for(std::size_t ip=0;ip<ref.ip_points.size();++ip){
        const auto& p=ref.ip_points[ip];
        const double w=p.w*p.detJ;
        const auto& H=compiled.H[ip];
        auto& E=out.E[ip];auto& B=out.B[ip];
        for(int m=0;m<8;++m){
            const auto e=map.evaluate(H[m]);
            E(m)=e.value-compiled.offset[ip](m);
            B.row(m)=e.gradient.transpose();
        }
        const Vec8 S=c.C*E;
        out.force.noalias()+=w*B.transpose()*S;
        out.material.noalias()+=w*B.transpose()*c.C*B;
        for(int m=0;m<8;++m)total.noalias()+=w*S(m)*H[m];
        const auto a1=ex::rotate_field([&](int){return p.basis.col(0);});
        const auto a2=ex::rotate_field([&](int){return p.basis.col(1);});
        const auto drill=ex::compile<4,24>(ex::concatenate_fields(x,a1,a2),context);
        const auto& Hd=compiled.drill[ip];
        const auto e=drill.evaluate(Hd);
        const double gamma=e.value;
        const Vec24 Bd=e.gradient;
        const double kd=w*Shell::drill_scale*std::abs(c.C(2,2));
        out.drill_force.noalias()+=kd*gamma*Bd;
        out.drilling.noalias()+=kd*Bd*Bd.transpose();
        drill.add_hessian(Hd,out.drilling,kd*gamma);
    }
    map.add_hessian(total,out.geometric);
    out.geometric=(0.5*(out.geometric+out.geometric.transpose())).eval();
    out.force+=out.drill_force;
    out.tangent=out.material+out.geometric+out.drilling;
}
// The new path binds only the inputs of the mathematical graph.
// Material and quadrature remain outside the expression compiler.
template<bool Unrolled> struct ScalarWorkspace {
    frt_scalar::StrainKernel strain;
    frt_scalar::DrillKernel drill;
    template<class D> static auto matrix_input(const Eigen::MatrixBase<D>& x){
        ex::Tensor<ex::Shape<D::RowsAtCompileTime,D::ColsAtCompileTime>> t;
        for(int i=0;i<x.rows();++i)for(int j=0;j<x.cols();++j)t(i,j)=x(i,j);
        return t;
    }
    void run(const Case& c,const Vec24& q,Result& out){
        namespace f=frt_scalar;
        const auto& ref=c.element.reference_data();
        strain.bind(f::q,vector_tensor(q));
        strain.bind(f::X,matrix_input(ref.X));strain.bind(f::D,matrix_input(ref.d0));
        drill.bind(f::q,vector_tensor(q));drill.bind(f::X,matrix_input(ref.X));
        ex::Tensor<ex::Shape<5,4>> n,nr,ns;
        ex::Tensor<ex::Shape<4,4>> deskew;
        for(int t=0;t<4;++t){
            const auto& p=ref.tying_points[t];
            const Mat8 T=c.element.director_deskew_natural_transform(p);
            for(int j=0;j<4;++j){
                n(t+1,j)=p.shape(j);nr(t+1,j)=p.shape_rs(j,0);ns(t+1,j)=p.shape_rs(j,1);
                deskew(t,j)=T(t<2?6:7,j<3?j:(t<2?6:7));
            }
        }
        strain.bind(f::deskew,deskew);
        out.material.setZero();out.geometric.setZero();out.force.setZero();
        out.drilling.setZero();out.drill_force.setZero();
        for(std::size_t ip=0;ip<nip;++ip){
            const auto& p=ref.ip_points[ip];
            for(int j=0;j<4;++j){n(0,j)=p.shape(j);nr(0,j)=p.shape_rs(j,0);ns(0,j)=p.shape_rs(j,1);}
            strain.bind(f::N,n);strain.bind(f::Nr,nr);strain.bind(f::Ns,ns);
            ex::Tensor<ex::Shape<4>> mix;
            mix[0]=0.5*(1-p.s);mix[1]=0.5*(1+p.s);
            mix[2]=0.5*(1-p.r);mix[3]=0.5*(1+p.r);
            strain.bind(f::mix,mix);
            const double a=p.invJ(0,0),b=p.invJ(0,1),d=p.invJ(1,0),e=p.invJ(1,1);
            Eigen::Matrix3d P;
            P<<a*a,b*b,a*b,d*d,e*e,d*e,2*a*d,2*b*e,a*e+b*d;
            strain.bind(f::P,matrix_input(P));strain.bind(f::V,matrix_input(p.invJ));
            if constexpr(Unrolled)strain.evaluate_blocked<256,false,0,1>();
            else strain.evaluate_schedule<0,1>();
            const auto ev=strain.get<0>();const auto j=strain.get<1>();
            auto& E=out.E[ip];auto& B=out.B[ip];
            E=Eigen::Map<const Vec8>(ev.values.data());
            B=Eigen::Map<const Eigen::Matrix<double,8,24,Eigen::RowMajor>>(j.values.data());
            const Vec8 S=c.C*E;const double w=p.w*p.detJ;
            out.force.noalias()+=w*B.transpose()*S;
            out.material.noalias()+=w*B.transpose()*c.C*B;
            strain.bind(f::S,vector_tensor(S));
            if constexpr(Unrolled)strain.evaluate_blocked<256,false,2>();
            else strain.evaluate_schedule<2>();
            const auto g=strain.get<2>();
            out.geometric.noalias()+=w*Eigen::Map<const Eigen::Matrix<double,24,24,Eigen::RowMajor>>(g.values.data());
            drill.bind(f::N,n);drill.bind(f::A,vector_tensor(p.basis.col(0)));
            drill.bind(f::B,vector_tensor(p.basis.col(1)));
            drill.bind(f::na,vector_tensor(p.shape_ab.col(0)));drill.bind(f::nb,vector_tensor(p.shape_ab.col(1)));
            if constexpr(Unrolled)drill.evaluate_blocked<256,false>();
            else drill.evaluate_schedule<0,1>();
            const auto df=drill.get<0>();const auto dk=drill.get<1>();
            const double kd=w*Shell::drill_scale*std::abs(c.C(2,2));
            out.drill_force.noalias()+=kd*Eigen::Map<const Vec24>(df.values.data());
            out.drilling.noalias()+=kd*Eigen::Map<const Eigen::Matrix<double,24,24,Eigen::RowMajor>>(dk.values.data());
        }
        out.geometric=(0.5*(out.geometric+out.geometric.transpose())).eval();
        out.force+=out.drill_force;out.tangent=out.material+out.geometric+out.drilling;
    }
};
// All quadrature points in one strain graph and one drilling graph.
// Their numerical workspaces are per worker, never per element.
struct AllIPWorkspace {
    frt_all_ip::StrainKernel strain_kernel;
    frt_all_ip::DrillKernel drill_kernel;
    frt_all_ip::StrainKernel::IncrementalSession strain{strain_kernel};
    frt_all_ip::DrillKernel::IncrementalSession drill{drill_kernel};
    std::size_t first_steps=0,second_steps=0,drill_steps=0;
    template<class D> static auto matrix_input(const Eigen::MatrixBase<D>& x){
        return ScalarWorkspace<true>::matrix_input(x);
    }
    void run(const Case& c,const Vec24& q,Result& out){
        namespace f=frt_all_ip;
        const auto& ref=c.element.reference_data();
        strain.bind(f::q,vector_tensor(q));
        strain.bind(f::X,matrix_input(ref.X));strain.bind(f::D,matrix_input(ref.d0));
        drill.bind(f::q,vector_tensor(q));drill.bind(f::X,matrix_input(ref.X));
        ex::Tensor<ex::Shape<8,4>> n,nr,ns;
        ex::Tensor<ex::Shape<4,4>> deskew,V;
        ex::Tensor<ex::Shape<4,9>> P;
        ex::Tensor<ex::Shape<16>> mix,na,nb;
        ex::Tensor<ex::Shape<12>> A,B;
        ex::Tensor<ex::Shape<4>> kd;
        ex::Tensor<ex::Shape<32>> S;
        for(int t=0;t<4;++t){
            const auto& p=ref.tying_points[t];
            const Mat8 T=c.element.director_deskew_natural_transform(p);
            for(int j=0;j<4;++j){
                n(t+4,j)=p.shape(j);nr(t+4,j)=p.shape_rs(j,0);ns(t+4,j)=p.shape_rs(j,1);
                deskew(t,j)=T(t<2?6:7,j<3?j:(t<2?6:7));
            }
        }
        for(std::size_t ip=0;ip<nip;++ip){
            const auto& p=ref.ip_points[ip];
            for(int j=0;j<4;++j){
                n(ip,j)=p.shape(j);nr(ip,j)=p.shape_rs(j,0);ns(ip,j)=p.shape_rs(j,1);
                na[4*ip+j]=p.shape_ab(j,0);nb[4*ip+j]=p.shape_ab(j,1);
            }
            for(int j=0;j<3;++j){A[3*ip+j]=p.basis(j,0);B[3*ip+j]=p.basis(j,1);}
            mix[4*ip]=0.5*(1-p.s);mix[4*ip+1]=0.5*(1+p.s);
            mix[4*ip+2]=0.5*(1-p.r);mix[4*ip+3]=0.5*(1+p.r);
            const double a=p.invJ(0,0),b=p.invJ(0,1),d=p.invJ(1,0),e=p.invJ(1,1);
            const std::array<double,9> row{a*a,b*b,a*b,d*d,e*e,d*e,2*a*d,2*b*e,a*e+b*d};
            for(int j=0;j<10;++j)P(ip,j)=row[j];
            V(ip,0)=a;V(ip,1)=b;V(ip,2)=d;V(ip,3)=e;
            kd[ip]=p.w*p.detJ*Shell::drill_scale*std::abs(c.C(2,2));
        }
        strain.bind(f::N,n);strain.bind(f::Nr,nr);strain.bind(f::Ns,ns);
        strain.bind(f::deskew,deskew);strain.bind(f::mix,mix);
        strain.bind(f::P,P);strain.bind(f::V,V);
        strain.evaluate<0,1>();first_steps=strain.last_steps();
        const auto ev=strain.get<0>();const auto j=strain.get<1>();
        out.material.setZero();out.force.setZero();
        for(std::size_t ip=0;ip<nip;++ip){
            const auto& p=ref.ip_points[ip];
            auto& E=out.E[ip];auto& B=out.B[ip];
            E=Eigen::Map<const Vec8>(ev.values.data()+8*ip);
            B=Eigen::Map<const Eigen::Matrix<double,8,24,Eigen::RowMajor>>(j.values.data()+8*24*ip);
            const Vec8 stress=c.C*E;const double w=p.w*p.detJ;
            out.force.noalias()+=w*B.transpose()*stress;
            out.material.noalias()+=w*B.transpose()*c.C*B;
            for(int i=0;i<8;++i)S[8*ip+i]=w*stress(i);
        }
        strain.bind(f::S,S);strain.evaluate<2>();second_steps=strain.last_steps();
        const auto g=strain.get<2>();
        out.geometric=Eigen::Map<const Eigen::Matrix<double,24,24,Eigen::RowMajor>>(g.values.data());
        drill.bind(f::N,n);drill.bind(f::A,A);drill.bind(f::B,B);
        drill.bind(f::na,na);drill.bind(f::nb,nb);drill.bind(f::kd,kd);
        drill.evaluate<0,1>();drill_steps=drill.last_steps();
        const auto df=drill.get<0>();const auto dk=drill.get<1>();
        out.drill_force=Eigen::Map<const Vec24>(df.values.data());
        out.drilling=Eigen::Map<const Eigen::Matrix<double,24,24,Eigen::RowMajor>>(dk.values.data());
        out.geometric=(0.5*(out.geometric+out.geometric.transpose())).eval();
        out.force+=out.drill_force;out.tangent=out.material+out.geometric+out.drilling;
    }
};
// The workspace belongs to the evaluator/thread, never to an element.
// Both stateless modes overwrite it on every call, regardless of element ID.
// Structured graph: all IP coefficient matrices in one small symbolic
// kernel, followed by generic symmetric pullback through local SO(3) fields.
struct StructuredWorkspace {
    frt_structured::StrainKernel strain;
    frt_structured::drill::Kernel drill;
    frt_structured::StrainKernel::Coefficients H;
    frt_structured::drill::Kernel::Coefficients Hd;
    // Instrumentation is compiled out of the regular throughput benchmark.
    using Clock=std::chrono::steady_clock;
    static constexpr std::array<const char*,9> stage_names{
        "reference_inputs","strain_coefficients","drill_coefficients",
        "rotation_and_state","strain_field_map","strain_and_B",
        "material_force_and_weighted_forms","drilling_map_and_energy",
        "geometric_and_finalize"};
    std::array<double,stage_names.size()> profile_ns{};
    template<bool Profile=false> void run(const Case& c,const Vec24& q,Result& out){
        Clock::time_point tick;
        if constexpr(Profile)tick=Clock::now();
        auto mark=[&](std::size_t stage){
            if constexpr(Profile){
                const auto now=Clock::now();
                profile_ns[stage]+=std::chrono::duration<double,std::nano>(now-tick).count();
                tick=now;
            }
        };
        namespace f=frt_structured;
        const auto& ref=c.element.reference_data();
        ex::Tensor<ex::Shape<8,4>> n,nr,ns;
        ex::Tensor<ex::Shape<4,4>> deskew,V,dn,na,nb;
        ex::Tensor<ex::Shape<4,9>> P;
        ex::Tensor<ex::Shape<16>> mix;
        for(int t=0;t<4;++t){
            const auto& p=ref.tying_points[t];
            const Mat8 T=c.element.director_deskew_natural_transform(p);
            for(int j=0;j<4;++j){
                n(t+4,j)=p.shape(j);nr(t+4,j)=p.shape_rs(j,0);ns(t+4,j)=p.shape_rs(j,1);
                deskew(t,j)=T(t<2?6:7,j<3?j:(t<2?6:7));
            }
        }
        for(std::size_t ip=0;ip<nip;++ip){
            const auto& p=ref.ip_points[ip];
            for(int j=0;j<4;++j){
                n(ip,j)=dn(ip,j)=p.shape(j);nr(ip,j)=p.shape_rs(j,0);ns(ip,j)=p.shape_rs(j,1);
                na(ip,j)=p.shape_ab(j,0);nb(ip,j)=p.shape_ab(j,1);
            }
            mix[4*ip]=0.5*(1-p.s);mix[4*ip+1]=0.5*(1+p.s);
            mix[4*ip+2]=0.5*(1-p.r);mix[4*ip+3]=0.5*(1+p.r);
            const double a=p.invJ(0,0),b=p.invJ(0,1),d=p.invJ(1,0),e=p.invJ(1,1);
            const std::array<double,9> row{a*a,b*b,a*b,d*d,e*e,d*e,2*a*d,2*b*e,a*e+b*d};
            for(int j=0;j<9;++j)P(ip,j)=row[j];
            V(ip,0)=a;V(ip,1)=b;V(ip,2)=d;V(ip,3)=e;
        }
        mark(0);
        strain.bind(f::n,n);strain.bind(f::nr,nr);strain.bind(f::ns,ns);
        strain.bind(f::deskew,deskew);strain.bind(f::mix,mix);strain.bind(f::P,P);strain.bind(f::V,V);
        strain.coefficients(H);
        mark(1);
        drill.bind(f::drill::n,dn);drill.bind(f::drill::na,na);drill.bind(f::drill::nb,nb);
        drill.coefficients(Hd);
        mark(2);
        const auto state=state_at(c,q);
        mark(3);
        const FieldContext context{state};
        const auto x=ex::position_field();
        const auto d=ex::rotate_field([&](int a){return ref.d0.row(a).transpose();});
        const auto map=ex::compile<4,24>(ex::concatenate_fields(x,d),context);
        Rows<8> y0;y0.template topRows<4>()=ref.X;y0.template bottomRows<4>()=ref.d0;
        Quad<8> total=Quad<8>::Zero();
        out.material.setZero();out.geometric.setZero();out.force.setZero();
        out.drilling.setZero();out.drill_force.setZero();
        mark(4);
        for(std::size_t ip=0;ip<nip;++ip){
            const auto& p=ref.ip_points[ip];const double w=p.w*p.detJ;
            auto& E=out.E[ip];auto& B=out.B[ip];
            for(int m=0;m<8;++m){
                const auto& h=H[8*ip+m];
                const auto e=map.evaluate(h);
                E(m)=e.value-ex::quadratic_value(h,y0);
                B.row(m)=e.gradient.transpose();
            }
            mark(5);
            const Vec8 S=c.C*E;
            out.force.noalias()+=w*B.transpose()*S;
            out.material.noalias()+=w*B.transpose()*c.C*B;
            for(int m=0;m<8;++m)total.noalias()+=w*S(m)*H[8*ip+m];
            mark(6);
            const auto a1=ex::rotate_field([&](int){return p.basis.col(0);});
            const auto a2=ex::rotate_field([&](int){return p.basis.col(1);});
            const auto dm=ex::compile<4,24>(ex::concatenate_fields(x,a1,a2),context);
            dm.add_squared_energy(Hd[ip],out.drilling,out.drill_force,w*Shell::drill_scale*std::abs(c.C(2,2)));
            mark(7);
        }
        map.add_symmetric_hessian(total,out.geometric);
        out.geometric=(0.5*(out.geometric+out.geometric.transpose())).eval();
        out.force+=out.drill_force;out.tangent=out.material+out.geometric+out.drilling;
        mark(8);
    }
};
struct ExpressionWorkspace {
    ReferenceKernel scratch;
    void cached(const Case& c,const Vec24& q,Result& out){
        expression_run(c,q,out,*c.expression);
    }
    void stateless(const Case& c,const Vec24& q,Result& out){
        const auto maps=compact_reference(c.element);
        prepare_reference(c.element,maps,scratch);
        expression_run(c,q,out,scratch);
    }
    void generic(const Case& c,const Vec24& q,Result& out){
        const auto maps=compact_reference(c.element);
        prepare_forms(c.element,maps,scratch,generic_raw,generic_drill);
        expression_run<GenericMap>(c,q,out,scratch);
    }
    void automatic(const Case& c,const Vec24& q,Result& out){
        const auto maps=compact_reference(c.element);
        prepare_forms(c.element,maps,scratch,automatic_raw,automatic_drill);
        automatic_run(c,q,out,scratch);
    }
    void compact(const Case& c,const Vec24& q,Result& out){
        prepare_reference(c.element,*c.compact,scratch);
        expression_run(c,q,out,scratch);
    }
};
template<class A,class B> void check(const Eigen::MatrixBase<A>& a,const Eigen::MatrixBase<B>& b,double& error,const char* name){
    if(!a.allFinite()||!b.allFinite())throw std::runtime_error(std::string("nonfinite ")+name);
    const double e=(a-b).cwiseAbs().maxCoeff();
    const double scale=1.0+std::max(a.cwiseAbs().maxCoeff(),b.cwiseAbs().maxCoeff());
    error=std::max(error,e);
    if(e>2e-10*scale)throw std::runtime_error(std::string("mismatch ")+name+" error="+std::to_string(e));
}
double consume(const Result& r,std::size_t i){
#if defined(__GNUC__) || defined(__clang__)
    asm volatile("" : : "g"(r.E.data()),"g"(r.B.data()),"g"(&r) : "memory");
#endif
    return r.E[i%r.E.size()](i%8)+r.B[i%r.B.size()](i%8,i%24)
        +r.material(i%24,(i/24)%24)+r.geometric(i%24,(i/24)%24)
        +r.drilling(i%24,(i/24)%24)+r.force(i%24)+r.tangent(i%24,(i/24)%24);
}
template<class Fn> std::pair<double,double> measure(Fn&& fn,std::array<Case,cases_count>& cases,Result& out,std::size_t n){
    double sum=0;
    for(std::size_t i=0;i<256;++i){auto& c=cases[i%cases_count];fn(c,c.q,out);sum+=consume(out,i);}
    if(!std::isfinite(sum))throw std::runtime_error("nonfinite warmup");
    sum=0;
    const auto begin=std::chrono::steady_clock::now();
    for(std::size_t i=0;i<n;++i){auto& c=cases[i%cases_count];fn(c,c.q,out);sum+=consume(out,i);}
    return {std::chrono::duration<double,std::nano>(std::chrono::steady_clock::now()-begin).count()/double(n),sum};
}
}
namespace fem::benchmark {
int shell_expression(int argc,char** argv){
    try{
        std::size_t n=10000;
        if(argc>4)throw std::runtime_error("Usage: FEMaster --benchmark-shell [elements] [all|native|expression|cached|stateless|compact|generic|automatic|scalar|scalar_loop|all_ip|structured|structured_profile|graphs]");
        if(argc>=3){
            const std::string arg=argv[2];
            if(arg.empty()||arg.find_first_not_of("0123456789")!=std::string::npos)throw std::runtime_error("invalid element count");
            const auto v=std::stoull(arg);
            if(v==0||v>std::numeric_limits<std::size_t>::max())throw std::runtime_error("invalid element count");
            n=static_cast<std::size_t>(v);
        }
        const std::string mode=argc==4?argv[3]:"all";
        const bool profile=mode=="structured_profile";
        const std::string selected=profile?"structured":(mode=="expression"?"cached":mode);
        if(selected=="graphs")return benchmark_shell_graphs();
        constexpr const char* names[]={"frt_native","frt_expression_cached","frt_expression_stateless","frt_expression_compact","frt_expression_generic","frt_expression_automatic","frt_expression_scalar","frt_expression_scalar_loop","frt_expression_all_ip","frt_expression_structured"};
        constexpr const char* modes[]={"native","cached","stateless","compact","generic","automatic","scalar","scalar_loop","all_ip","structured"};
        auto active=[&](int p){return selected=="all"||selected==modes[p];};
        if(!active(0)&&!active(1)&&!active(2)&&!active(3)&&!active(4)&&!active(5)&&!active(6)&&!active(7)&&!active(8)&&!active(9))throw std::runtime_error("invalid shell benchmark mode");
        Eigen::setNbThreads(1);
        std::array<Case,cases_count> cases;
        const auto setup=std::chrono::steady_clock::now();
        for(std::size_t i=0;i<cases.size();++i)init(cases[i],i);
        for(auto& c:cases){
            if(active(1))c.expression=std::make_unique<ReferenceKernel>(compile_reference(c.element));
            if(active(3))c.compact=std::make_unique<CompactReference>(compact_reference(c.element));
        }
        const auto setup_ms=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-setup).count();
        const auto& ref=cases[0].element.reference_data();
        const auto ips=ref.ip_points.size();
        NativeWorkspace native(ips,ref.tying_points.size());
        Result a(ips),b(ips);
        ExpressionWorkspace expr;
        ScalarWorkspace<true> scalar;
        ScalarWorkspace<false> scalar_loop;
        auto all_ip=std::make_unique<AllIPWorkspace>();
        auto structured=std::make_unique<StructuredWorkspace>();

        auto run=[&](int p,const Case& c,const Vec24& q,Result& out){
            switch(p){
                case 0:native.run(c,q,out);break;
                case 1:expr.cached(c,q,out);break;
                case 2:expr.stateless(c,q,out);break;
                case 3:expr.compact(c,q,out);break;
                case 4:expr.generic(c,q,out);break;
                case 5:expr.automatic(c,q,out);break;
                case 6:scalar.run(c,q,out);break;
                case 7:scalar_loop.run(c,q,out);break;
                case 8:all_ip->run(c,q,out);break;
                case 9:structured->run(c,q,out);break;

            }
        };
        std::cout<<"MITC4FRT full-element benchmark FP64 single thread\n"
                 <<"elements="<<n<<" repeats="<<repeats<<" cases="<<cases_count<<" IP/element="<<ips
                 <<" tying="<<ref.tying_points.size()<<" reference_setup_ms="<<setup_ms<<"\n"
                 <<"additional_cache_bytes_per_element: cached="<<sizeof(ReferenceKernel)
                 <<" stateless=0 compact="<<sizeof(CompactReference)<<" generic=0 automatic=0 scalar=0 scalar_loop=0 all_ip=0 structured=0"<<"\n"
                 <<"scalar_graph_nodes="<<frt_scalar::StrainKernel::graph_nodes<<"/"<<frt_scalar::DrillKernel::graph_nodes
                 <<" scalar_lowered_expressions="<<frt_scalar::StrainKernel::lowered_expressions<<"/"<<frt_scalar::DrillKernel::lowered_expressions
                 <<" scalar_lowering_cache_hits="<<frt_scalar::StrainKernel::lowering_cache_hits<<"/"<<frt_scalar::DrillKernel::lowering_cache_hits
                 <<" scalar_steps="<<frt_scalar::StrainKernel::full_steps<<"/"<<frt_scalar::DrillKernel::full_steps
                 <<" scalar_block_size=256 scalar_kernel_bytes="<<sizeof(ScalarWorkspace<true>)<<"\n"
                 <<"all_ip_graph_nodes="<<frt_all_ip::StrainKernel::graph_nodes<<"/"<<frt_all_ip::DrillKernel::graph_nodes
                 <<" all_ip_groups="<<frt_all_ip::StrainKernel::IncrementalSession::group_count<<"/"<<frt_all_ip::DrillKernel::IncrementalSession::group_count
                 <<" all_ip_workspace_bytes="<<sizeof(AllIPWorkspace)<<"\n"

                 <<"structured_coefficient_steps="<<frt_structured::StrainKernel::steps<<"/"<<frt_structured::drill::Kernel::steps
                 <<" structured_workspace_bytes="<<sizeof(StructuredWorkspace)<<"\n"
                 <<"expression_coefficient_workspace_bytes_per_thread="<<sizeof(ExpressionWorkspace)
                 <<" (excludes automatic temporaries and common native reference geometry)\n";
        for(int p=1;p<10;++p)if(active(p)){
            std::array<double,8> err{};
            double fd=0;
            for(const auto& c:cases){
                native.run(c,c.q,a);run(p,c,c.q,b);
                for(std::size_t ip=0;ip<ips;++ip){
                    check(a.E[ip],b.E[ip],err[0],"strain");check(a.B[ip],b.B[ip],err[1],"B");
                }
                check(a.material,b.material,err[2],"material");check(a.geometric,b.geometric,err[3],"geometric");
                check(a.drilling,b.drilling,err[4],"drilling");check(a.force,b.force,err[5],"force");
                check(a.drill_force,b.drill_force,err[6],"drill force");check(a.tangent,b.tangent,err[7],"tangent");
                Vec24 v;for(int i=0;i<24;++i)v(i)=std::sin(0.7*i+0.4);v.normalize();
                constexpr double h=1e-6;
                const Vec24 exact=b.tangent*v;
                run(p,c,c.q+h*v,b);const Vec24 plus=b.force;
                run(p,c,c.q-h*v,b);const Vec24 minus=b.force;
                fd=std::max(fd,(exact-(plus-minus)/(2*h)).norm()/(1.0+exact.norm()));
            }
            if(p==8){
                auto check_incremental=[&](auto& workspace){
                auto* all_ip=&workspace;
                all_ip->run(cases[0],cases[0].q,b);
                std::cout<<"all_ip stage_steps="<<all_ip->first_steps<<"/"<<all_ip->second_steps<<"/"<<all_ip->drill_steps<<"\n";
                all_ip->run(cases[0],cases[0].q,b);
                if(all_ip->first_steps||all_ip->second_steps||all_ip->drill_steps)
                    throw std::runtime_error("unchanged inputs recomputed");
                std::cout<<"PASS "<<names[p]<<" unchanged inputs require zero scalar steps\n";
                };
                check_incremental(*all_ip);
            }
            if(fd>2e-7)throw std::runtime_error("directional tangent finite difference failed");
            std::cout<<"PASS "<<names[p]<<" max abs E/B/Kmat/Kgeo/Kdrill/f/fdrill/K:";
            for(double e:err)std::cout<<" "<<std::scientific<<e;
            std::cout<<"\nPASS "<<names[p]<<" directional tangent relative error="<<fd<<"\n";
        }
        // Rotate only the selected methods, and visit every selected method
        // exactly once per round. Never let an unmeasured zero into statistics.
        std::vector<int> methods;
        for(int p=0;p<int(std::size(modes));++p)if(active(p))methods.push_back(p);
        std::array<std::array<double,repeats>,std::size(modes)> times{};
        std::array<std::size_t,std::size(modes)> measured{};
        for(std::size_t r=0;r<repeats;++r){
            for(std::size_t j=0;j<methods.size();++j){
                const int p=methods[(j+r)%methods.size()];
                const auto m=measure([&](const Case& c,const Vec24& q,Result& out){run(p,c,q,out);},cases,b,n);
                times[p][r]=m.first;
                ++measured[p];
                std::cout<<"round="<<r+1<<" "<<names[p]
                         <<" ns/element="<<std::fixed<<std::setprecision(2)<<m.first
                         <<" ns/ip="<<m.first/ips<<" checksum="<<std::setprecision(12)<<m.second<<"\n";
            }
        }
        for(int p:methods){
            if(measured[p]!=repeats)throw std::runtime_error("incomplete benchmark rounds");
            auto& t=times[p];std::sort(t.begin(),t.end());
        }
        std::cout<<"MEDIAN (lower is better)\n";
        for(int p=0;p<10;++p){
            if(!active(p))continue;
            std::cout<<names[p]<<" ns/element="<<std::fixed<<std::setprecision(2)<<times[p][repeats/2]
                     <<" min="<<times[p].front()<<" max="<<times[p].back();
            if(active(0))std::cout<<" speedup_vs_native="<<times[0][repeats/2]/times[p][repeats/2]<<"x";
            std::cout<<"\n";
        }
        if(profile){
            // Profile separately, so instrumentation cannot bias the median.
            // Warmup is outside the profile; all cases and full outputs
            // match the normal benchmark. Clock-pair overhead is reported,
            // not subtracted from individual stages.
            constexpr std::size_t samples=10000;
            double checksum=0;
            for(std::size_t i=0;i<256;++i){const auto& c=cases[i%cases.size()];structured->run(c,c.q,b);}
            structured->profile_ns.fill(0);
            const auto start=StructuredWorkspace::Clock::now();
            for(std::size_t i=0;i<n;++i){
                const auto& c=cases[i%cases.size()];
                structured->run<true>(c,c.q,b);checksum+=consume(b,i);
            }
            const double wall=std::chrono::duration<double,std::nano>(StructuredWorkspace::Clock::now()-start).count()/double(n);
            double total=0;for(double v:structured->profile_ns)total+=v/double(n);
            double clock_ns=0;
            for(std::size_t i=0;i<samples;++i){
                const auto t0=StructuredWorkspace::Clock::now();
                const auto t1=StructuredWorkspace::Clock::now();
                clock_ns+=std::chrono::duration<double,std::nano>(t1-t0).count();
            }
            std::cout<<"STRUCTURED PROFILE (separate instrumented pass, raw timings)\n"
                     <<"profile_elements="<<n<<" wall_ns/element="<<wall
                     <<" stage_sum_ns/element="<<total<<" clock_pair_ns="<<clock_ns/samples
                     <<" checksum="<<checksum<<"\n";
            for(std::size_t j=0;j<structured->profile_ns.size();++j){
                const double ns=structured->profile_ns[j]/double(n);
                std::cout<<"stage="<<StructuredWorkspace::stage_names[j]
                         <<" ns/element="<<ns<<" percent="<<(total>0?100*ns/total:0)<<"\n";
            }
        }
        return 0;
    }catch(const std::exception& e){std::cerr<<"Shell benchmark failed: "<<e.what()<<"\n";return 1;}
}
}
