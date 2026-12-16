// Experimental microbenchmark: identical, unweighted total-Lagrangian IP outputs.
#include "../model/solid/c3d8.h"
#include <Eigen/Dense>
#include "solid_expression_paths.h"
#include "solid_unified.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>

namespace {
namespace ex = fem::expression;
using Mat83 = fem::StaticMatrix<8,3>;
using Mat624 = fem::StaticMatrix<6,24>;
using Mat8 = fem::StaticMatrix<8,8>;
static_assert(std::is_same_v<fem::Precision,double>, "Benchmark requires DOUBLE_PRECISION");
constexpr std::size_t ncases = 64, npaths = 19, repeats = 7;
constexpr const char* names[npaths] = {"expression_split", "expression_fused", "femaster_existing", "eigen_fused", "expression_unrolled", "expression_inline", "expression_ssa", "expression_factored", "expression_staged", "expression_hybrid", "expression_pullback", "expression_direct", "expression_reciprocal", "expression_factored_direct", "expression_pullback_direct", "expression_structured", "expression_compact_view", "expression_generic", "expression_unified"};

struct Case {
    ex::Tensor<ex::Shape<8,3>> X, u;
    ex::Tensor<ex::Shape<3>> xi;
    ex::Tensor<ex::Shape<6>> S;
    Mat83 Xe, ue;
    fem::Vec6 Se;
};
struct Result {
    ex::Tensor<ex::Shape<6>> E;
    ex::Tensor<ex::Shape<6,24>> B;
    ex::Tensor<ex::Shape<24,24>> G;
    double det{};
};

std::array<Case,ncases> make_cases() {
    std::array<Case,ncases> cases;
    constexpr double g = 0.5773502691896257645;
    for (std::size_t i=0; i<cases.size(); ++i) {
        auto& c=cases[i];
        const double a=double(i/8);
        for (int n=0; n<8; ++n) for (int d=0; d<3; ++d) {
            c.Xe(n,d)=c.X(n,d)=brick::signs[n][d]+0.08*std::sin(3*n+d+0.31*a);
            c.ue(n,d)=c.u(n,d)=0.12*std::cos(3*n+d+0.27*a);
        }
        for(int d=0; d<3; ++d) c.xi[d]=g*brick::signs[i%8][d];
        for(int j=0; j<6; ++j) c.Se(j)=c.S[j]=0.2*(j+1)+0.13*std::sin(0.7*i+j);
    }
    return cases;
}

void copy_EB(Result& out, const fem::Vec6& E, const Mat624& B) {
    Eigen::Map<fem::Vec6> e(out.E.values.data()); e=E;
    Eigen::Map<Eigen::Matrix<double,6,24,Eigen::RowMajor>> b(out.B.values.data()); b=B;
}

// Real FEMaster kinematic routines, plus the unweighted geometric assembly
// extracted from element_solid_compute.ipp. No material law is called.
void existing(fem::model::C3D8& element, const Case& c, Result& out) {
    const double r=c.xi[0], s=c.xi[1], t=c.xi[2];
    const Mat83 current=c.Xe+c.ue;
    const Mat83 grad=element.shape_derivatives_reference(c.Xe,r,s,t,out.det);
    const fem::Mat3 F=element.deformation_gradient(c.Xe,current,r,s,t);
    const Mat624 B=element.green_lagrange_strain_displacement(grad,F);
    copy_EB(out,fem::DeformationGradient(F).green_lagrange().voigt(),B);
    const fem::Mat3 stress=fem::PK2Stress(c.Se).tensor();
    out.G.values.fill(0.0);
    for(int a=0;a<8;++a) {
        const fem::Vec3 da=grad.row(a).transpose();
        for(int b=0;b<8;++b) {
            const fem::Vec3 db=grad.row(b).transpose();
            const double v=da.dot(stress*db);
            for(int d=0;d<3;++d) out.G(3*a+d,3*b+d)=v;
        }
    }
}

// Independent fixed-size Eigen baseline. Share dN, J0^{-1} and grad across
// E/B/G, and use an 8x8 product for G. Inputs are validated before timing.
void eigen_fused(const Case& c, Result& out) {
    Mat83 dN;
    for(int a=0;a<8;++a) for(int j=0;j<3;++j) {
        double v=0.125*brick::signs[a][j];
        for(int k=0;k<3;++k) if(k!=j) v*=1+brick::signs[a][k]*c.xi[k];
        dN(a,j)=v;
    }
    const fem::Mat3 J0=c.Xe.transpose()*dN;
    out.det=J0.determinant();
    const fem::Mat3 inv=J0.inverse();
    const Mat83 grad=dN*inv;
    const fem::Mat3 F=fem::Mat3::Identity()+c.ue.transpose()*grad;
    const fem::Mat3 C=F.transpose()*F;
    constexpr int pairs[6][2]={{0,0},{1,1},{2,2},{1,2},{0,2},{0,1}};
    for(int m=0;m<6;++m) {
        const int i=pairs[m][0],j=pairs[m][1];
        out.E[m]=i==j?0.5*(C(i,j)-1):C(i,j);
        for(int a=0;a<8;++a) for(int d=0;d<3;++d)
            out.B(m,3*a+d)=i==j?F(d,i)*grad(a,i):F(d,i)*grad(a,j)+F(d,j)*grad(a,i);
    }
    fem::Mat3 stress;
    stress << c.Se[0],c.Se[5],c.Se[4], c.Se[5],c.Se[1],c.Se[3], c.Se[4],c.Se[3],c.Se[2];
    const Mat83 gs=grad*stress;
    const Mat8 G=gs*grad.transpose();
    out.G.values.fill(0.0);
    for(int a=0;a<8;++a) for(int b=0;b<8;++b) for(int d=0;d<3;++d)
        out.G(3*a+d,3*b+d)=G(a,b);
}

template<bool Split> void evaluate_expression(brick::SolidKernel& k, const Case& c, Result& out) {
    k.bind(brick::X,c.X); k.bind(brick::u,c.u); k.bind(brick::xi,c.xi);
    if constexpr(Split) {
        k.evaluate(brick::E,brick::B,brick::detJ);
        k.bind(brick::S,c.S); k.evaluate(brick::Kgeo);
    } else {
        k.bind(brick::S,c.S); k.evaluate();
    }
    out.E=k.get(brick::E); out.B=k.get(brick::B);
    out.G=k.get(brick::Kgeo); out.det=k.get(brick::detJ)[0];
}

// All dense outputs must be materialized. Only sample a few values in the
// timed loop; full componentwise comparison is performed outside timing.
inline double consume(const Result& r, std::size_t i) {
#if defined(__GNUC__) || defined(__clang__)
    asm volatile("" : : "g"(&r) : "memory");
    return r.E[i%6]+r.B[i%144]+r.G[(i%8)*75]+r.det;
#else
    double sum=r.det;
    for(double v:r.E.values) sum+=v;
    for(double v:r.B.values) sum+=v;
    for(double v:r.G.values) sum+=v;
    return sum;
#endif
}

template<class F> std::pair<double,double> measure(F&& fn, const std::array<Case,ncases>& cases, std::size_t n) {
    Result out;
    double warm=0;
    for(std::size_t i=0;i<1024;++i) { fn(cases[i%ncases],out); warm+=consume(out,i); }
    // Keep warmup live without including any output in the timed interval.
    if(!std::isfinite(warm)) throw std::runtime_error("nonfinite warmup");
    double checksum=0;
    const auto start=std::chrono::steady_clock::now();
    for(std::size_t i=0;i<n;++i) { fn(cases[i%ncases],out); checksum+=consume(out,i); }
    const auto stop=std::chrono::steady_clock::now();
    return {std::chrono::duration<double,std::nano>(stop-start).count()/double(n),checksum};
}

void check(double x,double y,double& max_error) {
    if(!std::isfinite(x)||!std::isfinite(y)) throw std::runtime_error("nonfinite output");
    max_error=std::max(max_error,std::abs(x-y));
    if(std::abs(x-y)>1e-10*(1+std::max(std::abs(x),std::abs(y))))
        throw std::runtime_error("componentwise output mismatch");
}
void compare(const Result& a,const Result& b,std::array<double,4>& err) {
    for(std::size_t i=0;i<6;++i) check(a.E[i],b.E[i],err[0]);
    for(std::size_t i=0;i<144;++i) check(a.B[i],b.B[i],err[1]);
    for(std::size_t i=0;i<576;++i) check(a.G[i],b.G[i],err[2]);
    check(a.det,b.det,err[3]);
}

#if defined(EIGEN_VECTORIZE_AVX512)
constexpr int lanes=8;
#elif defined(EIGEN_VECTORIZE_AVX)
constexpr int lanes=4;
#else
constexpr int lanes=2;
#endif
using Packet=Eigen::Array<double,lanes,1>;
using BK=brick::factored::Kernel;
static_assert(BK::template scalar_identity_blocks<2,3>);
struct PackedCases {
    BK::BatchInput<Packet> inputs;

};
using PackedOutput=std::array<Result,lanes>;
void batch_expression(const PackedCases& c,PackedOutput& out){
    BK::BatchOutput<Packet> values;
    BK::evaluate_batch<Packet>(c.inputs,values);
    for(int l=0;l<lanes;++l){
        for(int i=0;i<6;++i)out[l].E[i]=BK::batch_component(brick::factored::E,values,i,l);
        for(int i=0;i<144;++i)out[l].B[i]=BK::batch_component(brick::factored::B,values,i,l);
        out[l].G.values.fill(0.0);
        for(int a=0;a<8;++a)for(int b=0;b<8;++b){
            const double v=BK::batch_component(brick::factored::G,values,(3*a)*24+3*b,l);
            for(int p=0;p<3;++p)out[l].G(3*a+p,3*b+p)=v;
        }
        out[l].det=BK::batch_component(brick::factored::detJ,values,0,l);
    }
}
// Independent manual packet reference, same AoS output and prepacked inputs.
// Explicit cofactor inverse avoids requiring Eigen matrix<Packet> traits.
void batch_eigen(const PackedCases& c,PackedOutput& out){
    std::array<Packet,24> X,u,dN,g;
    std::array<Packet,3> xi;std::array<Packet,6> S;
    for(int j=0;j<24;++j){X[j]=BK::batch_input(brick::X,c.inputs,j);u[j]=BK::batch_input(brick::u,c.inputs,j);}
    for(int j=0;j<3;++j)xi[j]=BK::batch_input(brick::xi,c.inputs,j);
    for(int j=0;j<6;++j)S[j]=BK::batch_input(brick::S,c.inputs,j);
    for(int a=0;a<8;++a)for(int j=0;j<3;++j){
        Packet v=Packet::Constant(0.125*brick::signs[a][j]);
        for(int d=0;d<3;++d)if(d!=j)v*=1.0+brick::signs[a][d]*xi[d];
        dN[3*a+j]=v;
    }
    std::array<Packet,9> J,inv,F,C;
    for(int i=0;i<3;++i)for(int j=0;j<3;++j){
        Packet v=Packet::Zero();for(int a=0;a<8;++a)v+=X[3*a+i]*dN[3*a+j];J[3*i+j]=v;
    }
    inv[0]=J[4]*J[8]-J[5]*J[7]; inv[1]=J[2]*J[7]-J[1]*J[8]; inv[2]=J[1]*J[5]-J[2]*J[4];
    inv[3]=J[5]*J[6]-J[3]*J[8]; inv[4]=J[0]*J[8]-J[2]*J[6]; inv[5]=J[2]*J[3]-J[0]*J[5];
    inv[6]=J[3]*J[7]-J[4]*J[6]; inv[7]=J[1]*J[6]-J[0]*J[7]; inv[8]=J[0]*J[4]-J[1]*J[3];
    const Packet det=J[0]*inv[0]+J[1]*inv[3]+J[2]*inv[6];
    const Packet reciprocal=1.0/det;for(auto& x:inv)x*=reciprocal;
    for(int a=0;a<8;++a)for(int j=0;j<3;++j){
        Packet v=Packet::Zero();for(int d=0;d<3;++d)v+=dN[3*a+d]*inv[3*d+j];g[3*a+j]=v;
    }
    for(int i=0;i<3;++i)for(int j=0;j<3;++j){
        Packet v=Packet::Constant(i==j?1.0:0.0);for(int a=0;a<8;++a)v+=u[3*a+i]*g[3*a+j];F[3*i+j]=v;
    }
    constexpr int pairs[6][2]={{0,0},{1,1},{2,2},{1,2},{0,2},{0,1}};
    for(int m=0;m<6;++m){
        const int i=pairs[m][0],j=pairs[m][1];
        Packet e=Packet::Zero();for(int d=0;d<3;++d)e+=F[3*d+i]*F[3*d+j];
        if(i==j)e=0.5*(e-1.0);
        for(int l=0;l<lanes;++l)out[l].E[m]=e[l];
        for(int a=0;a<8;++a)for(int d=0;d<3;++d){
            Packet v=F[3*d+i]*g[3*a+j];
            if(i!=j)v+=F[3*d+j]*g[3*a+i];
            for(int l=0;l<lanes;++l)out[l].B(m,3*a+d)=v[l];
        }
    }
    const std::array<Packet,9> stress{S[0],S[5],S[4],S[5],S[1],S[3],S[4],S[3],S[2]};
    std::array<Packet,24> gs;
    for(int a=0;a<8;++a)for(int j=0;j<3;++j){
        Packet v=Packet::Zero();for(int d=0;d<3;++d)v+=g[3*a+d]*stress[3*d+j];gs[3*a+j]=v;
    }
    for(int l=0;l<lanes;++l){out[l].G.values.fill(0.0);out[l].det=det[l];}
    for(int a=0;a<8;++a)for(int b=0;b<8;++b){
        Packet v=Packet::Zero();for(int d=0;d<3;++d)v+=gs[3*a+d]*g[3*b+d];
        for(int l=0;l<lanes;++l)for(int p=0;p<3;++p)out[l].G(3*a+p,3*b+p)=v[l];
    }
}
template<class Fn> void report_group(const char* label,Fn&& fn,std::size_t n){
    std::array<double,repeats> times{};
    double checksum=0;
    for(std::size_t r=0;r<repeats;++r){
        fn(1024);
        const auto begin=std::chrono::steady_clock::now();
        checksum=fn(n);
        times[r]=std::chrono::duration<double,std::nano>(std::chrono::steady_clock::now()-begin).count()/double(n);
    }
    std::sort(times.begin(),times.end());
    std::cout<<label<<" ns/ip="<<std::fixed<<std::setprecision(2)<<times[repeats/2]
             <<" min="<<times.front()<<" max="<<times.back()<<" checksum="<<std::setprecision(12)<<checksum<<'\n';
}
void extra_benchmarks(const std::array<Case,ncases>& cases,std::size_t n,const std::string& group){
    if(group=="batch" || group=="all"){
        // Both packet paths include packing from the same AoS cases in the timed loop.
        auto pack=[&](std::size_t i){
            PackedCases p;
            for(int l=0;l<lanes;++l){
                const auto& c=cases[(i+l)%ncases];
                BK::pack<Packet>(p.inputs,brick::X,c.X,l);
                BK::pack<Packet>(p.inputs,brick::u,c.u,l);
                BK::pack<Packet>(p.inputs,brick::xi,c.xi,l);
                BK::pack<Packet>(p.inputs,brick::S,c.S,l);

            }
            return p;
        };
        for(std::size_t i=0;i<ncases;i+=lanes){
            auto p=pack(i);PackedOutput a,b;
            batch_expression(p,a);batch_eigen(p,b);
            for(int l=0;l<lanes;++l){Result ref;eigen_fused(cases[(i+l)%ncases],ref);std::array<double,4> err{};compare(a[l],ref,err);compare(b[l],ref,err);}
        }
        std::cout<<"BATCH (dense outputs, AoS packing included, lanes="<<lanes<<") PASS\n";
        auto run=[&](auto fn,std::size_t count){
            PackedOutput out;double sum=0;
            for(std::size_t i=0;i<count;i+=lanes){
                auto p=pack(i);fn(p,out);
                for(int l=0;l<lanes && i+l<count;++l)sum+=consume(out[l],i+l);
            }
            return sum;
        };
        // Scalar reference uses the same dense output contract.
        report_group("batch_scalar_eigen",[&](std::size_t count){Result out;double sum=0;for(std::size_t i=0;i<count;++i){eigen_fused(cases[i%ncases],out);sum+=consume(out,i);}return sum;},n);
        report_group("batch_expression",[&](std::size_t count){return run(batch_expression,count);},n);
        report_group("batch_eigen_packet",[&](std::size_t count){return run(batch_eigen,count);},n);
    }
    if(group=="assembly" || group=="all"){
        // Eight points per element; only geometric tangent is accumulated.
        // Both paths also compute E and B. No material stiffness or global scatter.
        solid_bench_detail::AlternativePaths alt;
        using K=ex::Tensor<ex::Shape<24,24>>;
        auto dense=[&](const Case& c,Result& r,K& k){
            eigen_fused(c,r);
            for(std::size_t j=0;j<576;++j)k[j]+=r.det*r.G[j];
        };
        auto direct=[&](const Case& c,Result& r,K& k){
            const auto block=alt.compact_block(c,r);
            brick::compact::accumulate(block,k,r.det);
        };
        for(std::size_t i=0;i<ncases;i+=8){
            K a,b;Result r,s;
            for(std::size_t j=0;j<8;++j){dense(cases[i+j],r,a);direct(cases[i+j],s,b);std::array<double,4> e{};for(int q=0;q<6;++q)check(r.E[q],s.E[q],e[0]);for(int q=0;q<144;++q)check(r.B[q],s.B[q],e[1]);}
            double err=0;for(int j=0;j<576;++j)check(a[j],b[j],err);
        }
        std::cout<<"ASSEMBLY (weighted geometric tangent, eight IP/element) PASS\n";
        auto run=[&](auto fn,std::size_t count){
            double sum=0;Result r;
            for(std::size_t i=0;i<count;i+=8){
                K k;
                for(std::size_t j=0;j<8 && i+j<count;++j){
                    fn(cases[(i+j)%ncases],r,k);
#if defined(__GNUC__) || defined(__clang__)
                    asm volatile("" : : "g"(r.E.values.data()),"g"(r.B.values.data()) : "memory");
#endif
                    sum+=r.E[(i+j)%6]+r.B[(i+j)%144];
                }
#if defined(__GNUC__) || defined(__clang__)
                asm volatile("" : : "g"(&k) : "memory");
#endif
                sum+=k[(i/8)%576];
            }
            return sum;
        };
        report_group("assembly_eigen_dense",[&](std::size_t count){return run(dense,count);},n);
        report_group("assembly_expression_direct",[&](std::size_t count){return run(direct,count);},n);
    }
}

} // namespace

namespace fem::benchmark {
int solid_expression(int argc,char** argv) {
    try {
        std::size_t n=100000;
        if(argc>4) throw std::runtime_error("Usage: FEMaster --benchmark-solid [iterations] [path|all]");
        if(argc>=3) {
            const std::string arg=argv[2];
            if(arg.empty() || arg.find_first_not_of("0123456789")!=std::string::npos)
                throw std::runtime_error("iterations must be a positive integer");
            const auto v=std::stoull(arg);
            if(v==0 || v>std::numeric_limits<std::size_t>::max()) throw std::runtime_error("invalid iteration count");
            n=static_cast<std::size_t>(v);
        }
        const std::string group=argc==4?argv[3]:"all";
        std::size_t selected=npaths;
        if(group!="all" && group!="compare" && group!="batch" && group!="assembly"){
            for(std::size_t p=0;p<npaths;++p)if(std::string(argv[3])==names[p])selected=p;
            if(selected==npaths)throw std::runtime_error("unknown benchmark path");
        }
        Eigen::setNbThreads(1);
        const auto cases=make_cases();
        if(group=="batch" || group=="assembly"){extra_benchmarks(cases,n,group);return 0;}
        model::C3D8 element(0,std::array<Index,8>{0,1,2,3,4,5,6,7});
        brick::SolidKernel split, fused;
        auto p0=[&](const Case& c,Result& r){ evaluate_expression<true>(split,c,r); };
        auto p1=[&](const Case& c,Result& r){ evaluate_expression<false>(fused,c,r); };
        auto p2=[&](const Case& c,Result& r){ existing(element,c,r); };
        auto p3=[&](const Case& c,Result& r){ eigen_fused(c,r); };
        solid_bench_detail::AlternativePaths alt;
        solid_bench_detail::UnifiedSolid unified;
        auto paths=std::tuple{p0,p1,p2,p3,
            [&](const Case& c,Result& r){alt.run<4>(c,r);},
            [&](const Case& c,Result& r){alt.run<5>(c,r);},
            [&](const Case& c,Result& r){alt.run<6>(c,r);},
            [&](const Case& c,Result& r){alt.run<7>(c,r);},
            [&](const Case& c,Result& r){alt.run<8>(c,r);},
            [&](const Case& c,Result& r){alt.run<9>(c,r);},
            [&](const Case& c,Result& r){alt.run<10>(c,r);},
            [&](const Case& c,Result& r){alt.run<11>(c,r);},
            [&](const Case& c,Result& r){alt.run<12>(c,r);},
            [&](const Case& c,Result& r){alt.run<13>(c,r);},
            [&](const Case& c,Result& r){alt.run<14>(c,r);},
            [&](const Case& c,Result& r){alt.run<15>(c,r);},
            [&](const Case& c,Result& r){alt.run<16>(c,r);},
            [&](const Case& c,Result& r){alt.run<17>(c,r);},
            [&](const Case& c,Result& r){unified.run(c.X.values,c.u.values,c.xi.values,c.S.values,r.E.values,r.B.values,r.G.values,r.det);}};
        std::array<std::array<double,4>,npaths> errors{};
        auto active=[&](std::size_t p){return group=="compare" ? (p==1 || p==2 || p==3 || p==16 || p==18) : (selected==npaths || selected==p);};
        for(const auto& c:cases) {
            Result ref, out; p2(c,ref);
            for(std::size_t p=0;p<npaths;++p) if(active(p)){
                solid_bench_detail::dispatch(p,paths,[&](auto& fn){fn(c,out);});
                compare(out,ref,errors[p]);
            }
        }
        std::cout << "C3D8 total-Lagrangian IP benchmark; FP64; single thread\n"
                  << "iterations=" << n << " repeats=" << repeats << " cases=" << ncases << "\n"
                  << "original_steps=" << brick::SolidKernel::full_steps
                  << " factored_steps=" << brick::factored::Kernel::full_steps
                  << " staged_steps=" << brick::staged::GeometryKernel::full_steps << "+" << brick::staged::StrainKernel::full_steps
                  << " pullback_steps=" << brick::pullback::Kernel::full_steps
                  << " local_steps=" << brick::structured::LocalKernel::full_steps
                  << " shared_reciprocals=" << brick::SolidKernel::shared_reciprocals << "\n"
                  << "unified_nodes=" << unified.graph_nodes() << " unified_bytes=" << unified.storage_bytes() << "\n";
        for(std::size_t p=0;p<npaths;++p) if(active(p)){
            std::cout << "PASS " << names[p] << " max_abs_error E/B/G/det:";
            for(double e:errors[p]) std::cout << ' ' << std::scientific << e;
            std::cout << '\n';
        }
        std::array<std::array<double,repeats>,npaths> times{};
        for(std::size_t r=0;r<repeats;++r) {
            std::array<double,npaths> checks{};
            for(std::size_t j=0;j<npaths;++j) {
                const auto p=(j+r)%npaths;
                if(!active(p))continue;
                const auto m=solid_bench_detail::dispatch(p,paths,[&](auto& fn){return measure(fn,cases,n);});
                times[p][r]=m.first; checks[p]=m.second;
                std::cout << "round=" << r+1 << " " << names[p] << " ns/ip=" << std::fixed << std::setprecision(2) << m.first
                          << " total_ms=" << m.first*double(n)/1e6 << " checksum=" << std::setprecision(12) << m.second << '\n';
            }
            if(selected==npaths)for(std::size_t p=0;p<npaths;++p)if(active(p)) { double err=0; check(checks[p],checks[2],err); }
        }
        for(auto& t:times) std::sort(t.begin(),t.end());
        const double base=times[3][repeats/2];
        std::cout << "MEDIAN (lower is better)\n";
        for(std::size_t p=0;p<npaths;++p)if(active(p)){
            std::cout << names[p] << " ns/ip=" << std::fixed << std::setprecision(2) << times[p][repeats/2]
                      << " min=" << times[p][0] << " max=" << times[p][repeats-1];
            if(selected==npaths)std::cout << " relative_to_eigen=" << times[p][repeats/2]/base << "x";
            std::cout << '\n';
        }
        if(group=="all")extra_benchmarks(cases,n,group);
        return 0;
    } catch(const std::exception& e) { std::cerr << "Solid benchmark failed: " << e.what() << '\n'; return 1; }
}
} // namespace fem::benchmark
