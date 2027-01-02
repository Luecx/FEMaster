#include "kernels.h"


#ifdef FEM_KINEMATIC_QUANTITIES_BENCHMARK
#include "../../../src/kinematics/shell_strain.h"
#include "../../../src/kinematics/drilling_strain.h"
#include "../../../src/kinematics/detail/compose.h"
#else
#include "../../condensation/evaluate_condensed_quadratic.h"
#endif
#include <Eigen/Dense>
#include <array>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace shell_potential {
template<int M,int N> using Mat=Eigen::Matrix<double,M,N,Eigen::RowMajor>;
template<int M> using Vec=Eigen::Matrix<double,M,1>;
using V3=Vec<3>;using V4=Vec<4>;using V8=Vec<8>;using V24=Vec<24>;
using M3=Mat<3,3>;using M8=Mat<8,8>;using M24=Mat<24,24>;
using Bmat=Mat<8,24>;using Y8=Mat<8,3>;
constexpr double signs[4][2]={{-1,-1},{1,-1},{1,1},{-1,1}};
constexpr double gauss=0.5773502691896257645;
constexpr int count=16,repeats=7;
struct Point {
    V4 n,nr,ns,na,nb;
    M3 basis;
    M8 local,deskew;
    V8 E0;
    double r,s,w;
};
#ifndef FEM_KINEMATIC_QUANTITIES_BENCHMARK
struct CompleteReference {
    Mat<4,3> D;
    std::array<double,32> n,nr,ns;
    std::array<double,16> na,nb;
    std::array<double,36> basis;
    std::array<double,256> local;
    std::array<double,512> deskew;
    std::array<double,64> E0;
    std::array<double,4> weights;
    M3 center;
    double center_weight;
};
#else
#include "quantity_reference.h"
#endif
struct Case {
    Mat<4,3> X,D;V24 q;M8 C;
    std::array<Point,8> points; // first four IP, last four tying
#ifdef FEM_KINEMATIC_QUANTITIES_BENCHMARK
    QuantityReference quantity;
    std::array<std::array<M8,8>,8> cached_forms;
#else
    CompleteReference complete;
#endif
};
void shapes(double r,double s,V4& n,V4& nr,V4& ns) {
    for(int a=0;a<4;++a) {
        n(a)=0.25*(1+r*signs[a][0])*(1+s*signs[a][1]);
        nr(a)=0.25*signs[a][0]*(1+s*signs[a][1]);
        ns(a)=0.25*signs[a][1]*(1+r*signs[a][0]);
    }
}
// Independent homogeneous quadratic strain forms, as in the previous
// structured FRT benchmark. Used only by the Eigen reference path.
std::array<M8,8> forms(const Point& p) {
    V8 xr=V8::Zero(),xs=xr,dr=xr,ds=xr,dv=xr;
    xr.head<4>()=p.nr;xs.head<4>()=p.ns;
    dr.tail<4>()=p.nr;ds.tail<4>()=p.ns;dv.tail<4>()=p.n;
    auto sym=[](const V8& a,const V8& b)->M8{return a*b.transpose()+b*a.transpose();};
    return {xr*xr.transpose(),xs*xs.transpose(),sym(xr,xs),sym(xr,dr),
            sym(xs,ds),sym(xr,ds)+sym(xs,dr),sym(xr,dv),sym(xs,dv)};
}
V8 raw_value(const Y8& y,const Point& p) {
    const V3 xr=y.topRows<4>().transpose()*p.nr,xs=y.topRows<4>().transpose()*p.ns;
    const V3 dr=y.bottomRows<4>().transpose()*p.nr,ds=y.bottomRows<4>().transpose()*p.ns,dv=y.bottomRows<4>().transpose()*p.n;
    V8 e;e<<0.5*xr.squaredNorm(),0.5*xs.squaredNorm(),xr.dot(xs),xr.dot(dr),xs.dot(ds),
            xr.dot(ds)+xs.dot(dr),xr.dot(dv),xs.dot(dv);return e;
}
Point make_point(const Case& c,double r,double s) {
    Point p;p.r=r;p.s=s;shapes(r,s,p.n,p.nr,p.ns);
    const V3 xr=c.X.transpose()*p.nr,xs=c.X.transpose()*p.ns;
    const V3 normal=xr.cross(xs);p.w=normal.norm();
    p.basis.col(0)=xr.normalized();p.basis.col(2)=normal/p.w;
    p.basis.col(1)=p.basis.col(2).cross(p.basis.col(0)).normalized();
    p.basis.col(0)=p.basis.col(1).cross(p.basis.col(2)).normalized();
    Mat<2,2> J;J.row(0)=xr.transpose()*p.basis.leftCols<2>();J.row(1)=xs.transpose()*p.basis.leftCols<2>();
    const Mat<2,2> V=J.inverse();
    p.na=V(0,0)*p.nr+V(0,1)*p.ns;p.nb=V(1,0)*p.nr+V(1,1)*p.ns;
    const double a=V(0,0),b=V(0,1),d=V(1,0),e=V(1,1);
    M3 P;P<<a*a,b*b,a*b,d*d,e*e,d*e,2*a*d,2*b*e,a*e+b*d;
    p.local.setZero();p.local.block<3,3>(0,0)=P;p.local.block<3,3>(3,3)=P;p.local.block<2,2>(6,6)=V;
    const V3 D=p.basis.transpose()*c.D.transpose()*p.n;
    Mat<2,3> coupling;coupling<<2*D(0),0,D(1),0,2*D(1),D(0);
    p.deskew.setIdentity();p.deskew.block<2,3>(6,0)=-J*coupling*P/D(2);
    p.deskew.block<2,2>(6,6)=Mat<2,2>::Identity()/D(2);
    Y8 y;y.topRows<4>()=c.X;y.bottomRows<4>()=c.D;
    p.E0=raw_value(y,p);
    return p;
}
#ifndef FEM_KINEMATIC_QUANTITIES_BENCHMARK
CompleteReference prepare_complete(const Case& c) {
    CompleteReference d;
    auto verify=[](const double* a,const double* b,int n){
        for(int i=0;i<n;++i)
            if(!std::isfinite(a[i])||std::abs(a[i]-b[i])>1e-11*(1.+std::abs(b[i])))
                throw std::runtime_error("generated reference geometry mismatch");
    };
    for(int a=0;a<4;++a) {
        V4 n,nr,ns;
        complete_shapes(&signs[a][0],&signs[a][1],n.data(),nr.data(),ns.data());
        complete_director(c.X.data(),nr.data(),ns.data(),d.D.data()+3*a);
    }
    verify(d.D.data(),c.D.data(),12);
    for(int i=0;i<8;++i) {
        const auto& p=c.points[i];
        auto* n=d.n.data()+4*i;auto* nr=d.nr.data()+4*i;auto* ns=d.ns.data()+4*i;
        complete_shapes(&p.r,&p.s,n,nr,ns);
        V4 na,nb;M3 basis;M8 local;double w;
        auto* deskew=d.deskew.data()+64*i;auto* ref=d.E0.data()+8*i;
        complete_reference(c.X.data(),d.D.data(),n,nr,ns,na.data(),nb.data(),basis.data(),local.data(),deskew,ref,&w);
        verify(n,p.n.data(),4);verify(nr,p.nr.data(),4);verify(ns,p.ns.data(),4);
        verify(na.data(),p.na.data(),4);verify(nb.data(),p.nb.data(),4);
        verify(basis.data(),p.basis.data(),9);verify(local.data(),p.local.data(),64);
        verify(deskew,p.deskew.data(),64);verify(ref,p.E0.data(),8);verify(&w,&p.w,1);
        if(i<4) {
            std::copy_n(na.data(),4,d.na.data()+4*i);
            std::copy_n(nb.data(),4,d.nb.data()+4*i);
            std::copy_n(basis.data(),9,d.basis.data()+9*i);
            std::copy_n(local.data(),64,d.local.data()+64*i);
            d.weights[i]=w;
        }
    }
    const double zero=0.;V4 n,nr,ns,na,nb;
    M3 basis;M8 local,deskew;V8 ref;
    complete_shapes(&zero,&zero,n.data(),nr.data(),ns.data());
    complete_reference(c.X.data(),d.D.data(),n.data(),nr.data(),ns.data(),na.data(),nb.data(),
                       basis.data(),local.data(),deskew.data(),ref.data(),&d.center_weight);
    d.center=local.block<3,3>(0,0);
    const auto pt=make_point(c,0.,0.);
    verify(&d.center_weight,&pt.w,1);
    const M3 P=pt.local.block<3,3>(0,0);verify(d.center.data(),P.data(),9);
    return d;
}
#else
QuantityReference prepare_quantity(const Case& c);
#endif
Case make_case(int i) {
    Case c;for(int a=0;a<4;++a) {
        const double r=signs[a][0],s=signs[a][1];
        c.X.row(a)<<1.1*r+0.12*s+0.025*i*r*s,0.85*s+0.04*r,0.035*(i%4)*r*s;
    }
    for(int a=0;a<4;++a) {
        V4 n,nr,ns;shapes(signs[a][0],signs[a][1],n,nr,ns);
        const V3 xr=c.X.transpose()*nr,xs=c.X.transpose()*ns;
        c.D.row(a)=xr.cross(xs).normalized().transpose();
    }
    const double coords[8][2]={{-gauss,-gauss},{gauss,-gauss},{gauss,gauss},{-gauss,gauss},
                               {0,-1},{0,1},{-1,0},{1,0}};
    for(int a=0;a<8;++a)c.points[a]=make_point(c,coords[a][0],coords[a][1]);
    M8 L=M8::Identity();for(int a=0;a<8;++a){
        L(a,a)=0.7+0.12*a;for(int b=0;b<a;++b)L(a,b)=0.035*std::sin(a+2*b+0.1*i);
    } c.C=L*L.transpose();
    for(int a=0;a<4;++a)for(int d=0;d<6;++d) {
        const double amplitude=i==0?0.:i==1?1e-8:i==2?1e-4:i==3?0.01:i==15?1.2:0.08+0.035*i;
        c.q(6*a+d)=amplitude*std::sin(0.7*i+1.3*a+0.9*d)*(d<3?0.35:1.);
    }
    if(i==4) {
        V3 theta;theta<<0.32,-0.47,0.28;
        const double angle=theta.norm();
        const M3 R=Eigen::AngleAxisd(angle,theta/angle).toRotationMatrix();
        for(int a=0;a<4;++a) {
            c.q.segment<3>(6*a)=(R-M3::Identity())*c.X.row(a).transpose()+V3::Constant(0.13);
            c.q.segment<3>(6*a+3)=theta;
        }
    }
#ifdef FEM_KINEMATIC_QUANTITIES_BENCHMARK
    c.quantity=prepare_quantity(c);
    for (int p=0;p<8;++p) c.cached_forms[p]=forms(c.points[p]);
#else
    c.complete=prepare_complete(c);
#endif
    return c;
}
struct Rotation {
    M3 R; std::array<double,27> d; std::array<double,81> dd;
    M3 first(int k)const {
        M3 m;for(int i=0;i<9;++i)m.data()[i]=d[3*i+k];return m;
    }
    M3 second(int k,int l)const {
        M3 m;for(int i=0;i<9;++i)m.data()[i]=dd[9*i+3*k+l];return m;
    }
};
template<int M> struct FieldMap {
    Mat<M,3> y;
    std::array<M3,M> J;
    std::array<V3,M> reference;
    const std::array<Rotation,4>& rotations;
    FieldMap(const Case& c,const V24& q,const std::array<Rotation,4>& r):rotations(r) {
        for(int a=0;a<4;++a) {y.row(a)=c.X.row(a)+q.segment<3>(6*a).transpose();J[a].setIdentity();}
    }
    void rotated(int i,const V3& v) {
        reference[i]=v;const auto& r=rotations[i%4];y.row(i)=(r.R*v).transpose();
        for(int k=0;k<3;++k)J[i].col(k)=r.first(k)*v;
    }
    static int base(int i){return 6*(i%4)+(i<4?0:3);}
    template<int N> Mat<N,24> map_B(const Mat<N,M*3>& B) const {
        Mat<N,24> out=Mat<N,24>::Zero();
        for(int i=0;i<M;++i)out.template block<N,3>(0,base(i)).noalias()+=B.template block<N,3>(0,3*i)*J[i];
        return out;
    }
    V24 gradient(const Mat<M,3>& v) const {
        V24 out=V24::Zero();
        for(int i=0;i<M;++i)out.segment<3>(base(i)).noalias()+=J[i].transpose()*v.row(i).transpose();
        return out;
    }
    // Exact second-order pullback through independent nodal SO(3) fields.
    void hessian(const Mat<M,M>& H,const Mat<M,3>& grad,M24& K,double scale=1.) const {
        for(int i=0;i<M;++i)for(int j=0;j<M;++j) {
            const double w=scale*H(i,j);if(w==0.)continue;
            auto block=K.block<3,3>(base(i),base(j));
            if(i<4 && j<4)block.diagonal().array()+=w;
            else if(i<4)block.noalias()+=w*J[j];
            else if(j<4)block.noalias()+=w*J[i].transpose();
            else block.noalias()+=w*J[i].transpose()*J[j];
        }
        for(int i=4;i<M;++i)for(int a=0;a<3;++a)for(int b=0;b<3;++b)
            K(base(i)+a,base(i)+b)+=scale*grad.row(i).dot((rotations[i%4].second(a,b)*reference[i]).transpose());
    }
};
Mat<12,12> drill_form(const Point& p) {
    Mat<12,12> H=Mat<12,12>::Zero();
    H.block<4,4>(0,4)=0.5*p.nb*p.n.transpose();
    H.block<4,4>(0,8)=-0.5*p.na*p.n.transpose();
    H.block<4,4>(4,0)=H.block<4,4>(0,4).transpose();
    H.block<4,4>(8,0)=H.block<4,4>(0,8).transpose();
    return H;
}
struct Result {
    std::array<V8,4> E;std::array<Bmat,4> B;
    V24 f;M24 K;double energy;
};
#ifdef FEM_KINEMATIC_QUANTITIES_BENCHMARK
template<bool Cached>
void evaluate_reference_impl(const Case& c,const V24& q,Result& out) {
    auto point_forms=[&](int p)->decltype(auto) {
        if constexpr (Cached) return (c.cached_forms[p]);
        else return forms(c.points[p]);
    };
#else
void evaluate_reference(const Case& c,const V24& q,Result& out) {
    auto point_forms=[&](int p) { return forms(c.points[p]); };
#endif
    out.f.setZero();out.K.setZero();out.energy=0.;
    std::array<Rotation,4> rotations;
    for(int a=0;a<4;++a)rotation(q.data()+6*a+3,rotations[a].R.data(),rotations[a].d.data(),rotations[a].dd.data());
    FieldMap<8> map(c,q,rotations);for(int a=0;a<4;++a)map.rotated(4+a,c.D.row(a).transpose());
    std::array<V8,8> raw,weights;std::array<Bmat,8> B;
    for(int p=0;p<8;++p) {
        const auto& pt=c.points[p];weights[p].setZero();
            const auto& H=point_forms(p);
            for(int j=0;j<8;++j){
                const Y8 g=H[j]*map.y;raw[p](j)=0.5*(g.array()*map.y.array()).sum();
                B[p].row(j)=Eigen::Map<const Eigen::Matrix<double,1,24>>(g.data());
            }
        raw[p]-=pt.E0;
        if(p>=4) {raw[p]=(pt.deskew*raw[p]).eval();B[p]=(pt.deskew*B[p]).eval();}
    }
    M24 material=M24::Zero(),geo=M24::Zero(),drillK=M24::Zero();
    for(int ip=0;ip<4;++ip) {
        const auto& p=c.points[ip];auto E=raw[ip];Bmat b=B[ip];
        const double t[4]={0.5*(1-p.s),0.5*(1+p.s),0.5*(1-p.r),0.5*(1+p.r)};
        E(6)=t[0]*raw[4](6)+t[1]*raw[5](6);E(7)=t[2]*raw[6](7)+t[3]*raw[7](7);
        b.row(6)=t[0]*B[4].row(6)+t[1]*B[5].row(6);
        b.row(7)=t[2]*B[6].row(7)+t[3]*B[7].row(7);
        out.E[ip]=p.local*E;out.B[ip]=map.map_B<8>((p.local*b).eval());
        V8 S;double psi;
            S=c.C*out.E[ip];psi=0.5*out.E[ip].dot(S);
            out.f.noalias()+=p.w*out.B[ip].transpose()*S;
            material.noalias()+=p.w*out.B[ip].transpose()*c.C*out.B[ip];
        out.energy+=p.w*psi;
        const V8 weight=p.w*p.local.transpose()*S;
        weights[ip].head<6>()=weight.head<6>();
        for(int j=0;j<4;++j) {
            V8 tie=V8::Zero();tie(j<2?6:7)=t[j]*weight(j<2?6:7);
            weights[4+j].noalias()+=c.points[4+j].deskew.transpose()*tie;
        }
        FieldMap<12> dm(c,q,rotations);
        for(int a=0;a<4;++a){dm.rotated(4+a,p.basis.col(0));dm.rotated(8+a,p.basis.col(1));}
        Mat<12,12> H;Mat<12,3> gradient;double gamma;
            H=drill_form(p);gradient=H*dm.y;gamma=0.5*(gradient.array()*dm.y.array()).sum();
        const double kd=p.w*1e-5*std::abs(c.C(2,2));const V24 Bd=dm.gradient(gradient);
        out.energy+=0.5*kd*gamma*gamma;out.f.noalias()+=kd*gamma*Bd;
        drillK.noalias()+=kd*Bd*Bd.transpose();dm.hessian(H,gradient,drillK,kd*gamma);
    }
    M8 total=M8::Zero();
    for(int p=0;p<8;++p) {
        const auto& pt=c.points[p];
            const auto& H=point_forms(p);for(int j=0;j<8;++j)total.noalias()+=weights[p](j)*H[j];
    }
    map.hessian(total,(total*map.y).eval(),geo);
    out.K=material+geo+drillK;
}
#ifdef FEM_KINEMATIC_QUANTITIES_BENCHMARK
void evaluate_reference(const Case& c,const V24& q,Result& out) { evaluate_reference_impl<false>(c,q,out); }
void evaluate_reference_cached(const Case& c,const V24& q,Result& out) { evaluate_reference_impl<true>(c,q,out); }
#include "quantity_path.h"
#else
void evaluate_complete(const Case& c,const V24& q,Result& out) {
    const auto& d=c.complete;
    std::array<double,32> E;
    std::array<double,768> B;
    complete_element(c.X.data(),d.D.data(),q.data(),c.C.data(),
                     d.n.data(),d.nr.data(),d.ns.data(),d.na.data(),d.nb.data(),
                     d.basis.data(),d.local.data(),d.deskew.data(),d.E0.data(),d.weights.data(),
                     E.data(),B.data(),&out.energy,out.f.data(),out.K.data());
    for(int ip=0;ip<4;++ip) {
        out.E[ip]=Eigen::Map<const V8>(E.data()+8*ip);
        out.B[ip]=Eigen::Map<const Bmat>(B.data()+192*ip);
    }
}
using namespace fem::tensor_expression;
void evaluate_eas(const Case& c,const V24& q,Result& out) {
    const auto& d=c.complete;
    std::array<double,32> E;
    std::array<double,768> B;
    auto run=[&](auto kernel,const double* alpha,auto... outputs) {
        kernel(c.X.data(),d.D.data(),q.data(),c.C.data(),
               d.n.data(),d.nr.data(),d.ns.data(),d.na.data(),d.nb.data(),
               d.basis.data(),d.local.data(),d.deskew.data(),d.E0.data(),d.weights.data(),
               alpha,d.center.data(),&d.center_weight,outputs...);
    };
    evaluate_condensed_quadratic<24,4>(
        [&](const double* alpha,double* fa,double* Kaa) {
            run(eas_local,alpha,fa,Kaa);
        },
        [&](const double* alpha,double* f,double* K,double* fa,double* Kqa,double* Kaa) {
            run(eas_element,alpha,E.data(),B.data(),&out.energy,f,K,fa,Kqa,Kaa);
        },out.f.data(),out.K.data());
    for(int ip=0;ip<4;++ip) {
        out.E[ip]=Eigen::Map<const V8>(E.data()+8*ip);
        out.B[ip]=Eigen::Map<const Bmat>(B.data()+192*ip);
    }
}
// Independent EAS local equations, from the existing Eigen MITC path.
void validate_eas_reference(const Case& c,const Result& base,const Result& enhanced) {
    const auto center=make_point(c,0.,0.);
    auto P=center.local.block<3,3>(0,0);
    std::array<Mat<8,4>,4> M;
    Mat<4,4> H=Mat<4,4>::Zero();V4 r=V4::Zero();
    Mat<8,4> mean=Mat<8,4>::Zero();
    for(int ip=0;ip<4;++ip) {
        const auto& p=c.points[ip];
        Mat<3,4> m=Mat<3,4>::Zero();m(0,0)=p.r;m(1,1)=p.s;m(2,2)=p.r;m(2,3)=p.s;
        M[ip].setZero();M[ip].topRows<3>()=(center.w/p.w)*P*m;
        mean+=p.w*M[ip];
        H.noalias()+=p.w*M[ip].transpose()*c.C*M[ip];
        r.noalias()+=p.w*M[ip].transpose()*c.C*base.E[ip];
    }
    if(mean.norm()>1e-11)throw std::runtime_error("EAS zero mean failed");
    const V4 alpha=-H.ldlt().solve(r);
    V24 f=base.f;double energy=base.energy;
    for(int ip=0;ip<4;++ip) {
        const auto delta=(M[ip]*alpha).eval();
        const auto E=(base.E[ip]+delta).eval();
        if((E-enhanced.E[ip]).norm()>1e-10|| (base.B[ip]-enhanced.B[ip]).norm()>1e-10)
            throw std::runtime_error("EAS strain or partial B mismatch");
        const auto& p=c.points[ip];
        f.noalias()+=p.w*base.B[ip].transpose()*c.C*delta;
        energy+=0.5*p.w*(E.dot(c.C*E)-base.E[ip].dot(c.C*base.E[ip]));
    }
    if((f-enhanced.f).norm()>1e-10||std::abs(energy-enhanced.energy)>1e-10)
        throw std::runtime_error("EAS energy or force mismatch");
}
#endif
template<class A,class B> double check(const A& a,const B& b) {
    const double err=(a-b).cwiseAbs().maxCoeff();
    if(!a.allFinite()||!b.allFinite()||err>2e-10*(1.+a.cwiseAbs().maxCoeff()))throw std::runtime_error("shell result mismatch: "+std::to_string(err));
    return err;
}
using Path=void(*)(const Case&,const V24&,Result&);
std::pair<double,double> measure(Path path,const std::array<Case,count>& cases,std::size_t n) {
    Result out;for(int i=0;i<128;++i)path(cases[i%count],cases[i%count].q,out);
    double sum=0.;const auto start=std::chrono::steady_clock::now();
    for(std::size_t i=0;i<n;++i){
        const auto& c=cases[i%count];path(c,c.q,out);
#if defined(__GNUC__) || defined(__clang__)
        asm volatile("" : : "g"(&out) : "memory");
#endif
        sum+=out.energy+out.E[i%4](i%8)+out.B[i%4](i%8,i%24)+out.f(i%24)+out.K(i%24,(i/24)%24);
    }
    return {std::chrono::duration<double,std::nano>(std::chrono::steady_clock::now()-start).count()/double(n),sum};
}
}
#ifdef FEM_KINEMATIC_QUANTITIES_BENCHMARK
int main(int argc,char** argv) {
    using namespace shell_potential;
    try {
        const std::size_t n=argc==2?std::stoull(argv[1]):100000;
        Eigen::setNbThreads(1);
        std::array<Case,count> cases;
        for(int i=0;i<count;++i) cases[i]=make_case(i);
        std::cout<<"MITC4FRT KinematicQuantity benchmark FP64 single thread\n"
                 <<"elements="<<n<<" cases="<<count<<" IP/element=4 tying=4 repeats="<<repeats<<"\n";
        // Test the generic second-order composition separately.
        {
            fem::kinematics::KinematicQuantity<2,2> x; x.set_zero();
            x.value<<4.,5.; x.jacobian<<4.,0.,1.,1.; x.hessian[0](0,0)=2.;
            fem::kinematics::KinematicQuantity<1,2> y; y.value<<20.;
            y.jacobian<<5.,4.; y.hessian[0]<<0.,1.,1.,0.;
            const auto z=fem::kinematics::detail::compose(y,x);
            Vec<1> v; v<<20.; Mat<1,2> j; j<<24.,4.; Mat<2,2> H; H<<18.,4.,4.,0.;
            check(z.value,v);check(z.jacobian,j);check(z.hessian[0],H);
        }
        constexpr std::array<Path,4> paths{evaluate_reference,evaluate_reference_cached,evaluate_quantity_tying,evaluate_quantity_combined};
        constexpr std::array names{"eigen_quadratic","eigen_cached","quantity_tying","quantity_combined"};
        constexpr int variants=paths.size();
        for (const auto& c:cases) {
            Result a,b; evaluate_reference(c,c.q,a); evaluate_reference_cached(c,c.q,b);
            for (int ip=0;ip<4;++ip) { check(a.E[ip],b.E[ip]); check(a.B[ip],b.B[ip]); }
            check(a.f,b.f); check(a.K,b.K);
            if (std::abs(a.energy-b.energy)>1e-10) throw std::runtime_error("cached reference energy mismatch");
        }
        std::cout<<"PASS eigen_cached vs original reference\n";
        for (int k=2;k<variants;++k) {
            double ce=0.,cb=0.,cp=0.,cf=0.,ck=0.,cdf=0.,cdk=0.,cdh=0.;
            for (const auto& c:cases) {
                Result a,b,plus,minus; evaluate_reference(c,c.q,a);
                std::array<KinematicQuantity<8,24>,4> trace;
                if (k==2) evaluate_quantities<false>(c,c.q,b,&trace);
                else evaluate_quantities<true>(c,c.q,b,&trace);
                for(int ip=0;ip<4;++ip) {
                    ce=std::max(ce,check(a.E[ip],b.E[ip]));cb=std::max(cb,check(a.B[ip],b.B[ip]));
                }
                cf=std::max(cf,check(a.f,b.f));ck=std::max(ck,check(a.K,b.K));
                const double err=std::abs(a.energy-b.energy);
                if(!std::isfinite(b.energy)||err>1e-10*(1.+std::abs(a.energy))) throw std::runtime_error("energy mismatch");
                cp=std::max(cp,err);
                V24 v;for(int i=0;i<24;++i)v(i)=std::sin(0.7*i+0.4);v.normalize();
                constexpr double h=1e-6;
                paths[k](c,c.q+h*v,plus);paths[k](c,c.q-h*v,minus);
                cdf=std::max(cdf,std::abs((plus.energy-minus.energy)/(2*h)-b.f.dot(v))/(1.+std::abs(b.f.dot(v))));
                cdk=std::max(cdk,((plus.f-minus.f)/(2*h)-b.K*v).norm()/(1.+(b.K*v).norm()));
                for(int ip=0;ip<4;++ip) for(int j=0;j<8;++j) {
                    const V24 Hv=trace[ip].hessian[j]*v;
                    const V24 fd=((plus.B[ip].row(j)-minus.B[ip].row(j))/(2*h)).transpose();
                    cdh=std::max(cdh,(fd-Hv).norm()/(1.+Hv.norm()));
                    check(trace[ip].hessian[j],trace[ip].hessian[j].transpose());
                }
            }
            if(!(cdf<2e-7 && cdk<2e-7 && cdh<2e-7)) throw std::runtime_error("directional derivative mismatch");
            std::cout<<"PASS "<<names[k]<<" E/B/energy/force/K max abs: "<<ce<<" "<<cb<<" "<<cp<<" "<<cf<<" "<<ck
                     <<"\nPASS "<<names[k]<<" energy gradient="<<cdf<<" force tangent="<<cdk<<" strain Hessian="<<cdh<<"\n";
        }
        if(!n)return 0;
        std::array<std::array<double,repeats>,variants> times{};
        for(int r=0;r<repeats;++r){
            std::array<double,variants> sums{};
            for(int j=0;j<variants;++j){int k=(r+j)%variants;auto [time,sum]=measure(paths[k],cases,n);times[k][r]=time;sums[k]=sum;
                std::cout<<std::fixed<<std::setprecision(2)<<"round="<<r+1<<" "<<names[k]<<" ns/element="<<time<<" ns/ip="<<time/4<<" checksum="<<std::setprecision(12)<<sum<<"\n";
            }
            for(int k=1;k<variants;++k) if(!std::isfinite(sums[0])||!std::isfinite(sums[k])||std::abs(sums[0]-sums[k])>1e-9*(1.+std::abs(sums[0]))) throw std::runtime_error("checksum mismatch");
        }
        for(int k=0;k<variants;++k){std::sort(times[k].begin(),times[k].end());std::cout<<names[k]<<" median ns/element="<<times[k][repeats/2]<<"\n";}
    } catch (const std::exception& e) {std::cerr<<e.what()<<"\n";return 1;}
}
#else
int main(int argc,char** argv){
    using namespace shell_potential;
    try{
        const std::size_t n=argc==2?std::stoull(argv[1]):100000;
        Eigen::setNbThreads(1);
        std::array<Case,count> cases;for(int i=0;i<count;++i)cases[i]=make_case(i);
        std::cout<<"MITC4FRT shell potential benchmark FP64 single thread\n"
                 <<"elements="<<n<<" cases="<<count<<" IP/element=4 tying=4 repeats="<<repeats<<"\n";
        double ce=0.,cb=0.,cp=0.,cf=0.,ck=0.,cdf=0.,cdk=0.;
        double edf=0.,edk=0.;
        for(const auto& c:cases){
            Result a,plus,minus;evaluate_reference(c,c.q,a);
            V24 v;for(int i=0;i<24;++i)v(i)=std::sin(0.7*i+0.4);v.normalize();
            constexpr double h=1e-6;
            Result full;evaluate_complete(c,c.q,full);
            for(int ip=0;ip<4;++ip){ce=std::max(ce,check(a.E[ip],full.E[ip]));cb=std::max(cb,check(a.B[ip],full.B[ip]));}
            cf=std::max(cf,check(a.f,full.f));ck=std::max(ck,check(a.K,full.K));
            const double pe=std::abs(a.energy-full.energy);
            if(!std::isfinite(full.energy)||pe>1e-10*(1.+std::abs(a.energy)))throw std::runtime_error("complete energy mismatch");
            cp=std::max(cp,pe);
            // Finite differences of the complete expression itself.
            evaluate_complete(c,c.q+h*v,plus);evaluate_complete(c,c.q-h*v,minus);
            cdf=std::max(cdf,std::abs((plus.energy-minus.energy)/(2*h)-full.f.dot(v))/(1.+std::abs(full.f.dot(v))));
            cdk=std::max(cdk,((plus.f-minus.f)/(2*h)-full.K*v).norm()/(1.+(full.K*v).norm()));
            Result eas;evaluate_eas(c,c.q,eas);validate_eas_reference(c,a,eas);
            evaluate_eas(c,c.q+h*v,plus);evaluate_eas(c,c.q-h*v,minus);
            edf=std::max(edf,std::abs((plus.energy-minus.energy)/(2*h)-eas.f.dot(v))/(1.+std::abs(eas.f.dot(v))));
            edk=std::max(edk,((plus.f-minus.f)/(2*h)-eas.K*v).norm()/(1.+(eas.K*v).norm()));
        }
        if(!(cdf<2e-7 && cdk<2e-7))throw std::runtime_error("complete directional derivative mismatch");
        std::cout<<"PASS complete reference geometry\nPASS complete E/B/energy/force/K max abs: "<<ce<<" "<<cb<<" "<<cp<<" "<<cf<<" "<<ck
                 <<"\nPASS complete energy directional gradient="<<cdf<<" force directional tangent="<<cdk<<"\n";
        if(!(edf<2e-7 && edk<2e-7))throw std::runtime_error("EAS condensed directional derivative mismatch");
        std::cout<<"PASS EAS4 zero mean, reference energy/force/strain, local equilibrium\n"
                 <<"PASS EAS4 condensed energy gradient="<<edf<<" force tangent="<<edk<<"\n";
        if(!n)return 0;
        constexpr std::array<Path,3> paths{evaluate_reference,evaluate_complete,evaluate_eas};
        constexpr std::array names{"eigen_quadratic","expression_shell_complete","expression_shell_eas4"};
        constexpr int variants=paths.size();
        std::array<std::array<double,repeats>,variants> times{};
        for(int r=0;r<repeats;++r){
            std::array<double,variants> sums{};
            for(int j=0;j<variants;++j){int p=(r+j)%variants;auto [time,sum]=measure(paths[p],cases,n);times[p][r]=time;sums[p]=sum;
                std::cout<<std::fixed<<std::setprecision(2)<<"round="<<r+1<<" "<<names[p]<<" ns/element="<<time<<" ns/ip="<<time/4<<" checksum="<<std::setprecision(12)<<sum<<"\n";
            }
            if(!std::isfinite(sums.back()))throw std::runtime_error("EAS checksum nonfinite");
            constexpr int comparable=variants-1; // EAS describes a different physical element
            for(int p=1;p<comparable;++p) if(!std::isfinite(sums[0])||!std::isfinite(sums[p])||std::abs(sums[0]-sums[p])>1e-9*(1.+std::abs(sums[0])))
                throw std::runtime_error("checksum mismatch");
        }
        for(int p=0;p<variants;++p){std::sort(times[p].begin(),times[p].end());std::cout<<names[p]<<" median ns/element="<<times[p][repeats/2]<<"\n";}
    }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}

#endif
