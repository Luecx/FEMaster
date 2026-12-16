#include "solid_compare.h"
#include "../../src/benchmark/solid_unified.h"
#include <Eigen/Dense>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

namespace solid_compare {

constexpr std::size_t ncases=64, repeats=7;
using Mat83=Eigen::Matrix<double,8,3>;
using Mat83Row=Eigen::Matrix<double,8,3,Eigen::RowMajor>;

std::array<Case,ncases> cases() {
    std::array<Case,ncases> c{};
    constexpr double g=0.5773502691896257645;
    for (std::size_t i=0;i<ncases;++i) {
        const double a=double(i/8);
        for (int n=0;n<8;++n) for (int d=0;d<3;++d) {
            c[i].X[3*n+d]=signs[n][d]+0.08*std::sin(3*n+d+0.31*a);
            c[i].u[3*n+d]=0.12*std::cos(3*n+d+0.27*a);
        }
        for (int d=0;d<3;++d) c[i].xi[d]=g*signs[i%8][d];
        for (int j=0;j<6;++j) c[i].S[j]=0.2*(j+1)+0.13*std::sin(0.7*i+j);
    }
    return c;
}

// Independent fixed-size Eigen formulation, same dense output contract as
// the full FEMaster solid benchmark.
void eigen(const Case& c, Result& r) {
    const Eigen::Map<const Mat83Row> X(c.X.data()),u(c.u.data());
    Mat83 dN;
    for (int a=0;a<8;++a) for (int j=0;j<3;++j) {
        double v=0.125*signs[a][j];
        for (int k=0;k<3;++k) if (k!=j) v*=1+signs[a][k]*c.xi[k];
        dN(a,j)=v;
    }
    const Eigen::Matrix3d J=X.transpose()*dN;
    r.det=J.determinant();
    const Mat83 grad=dN*J.inverse();
    const Eigen::Matrix3d F=Eigen::Matrix3d::Identity()+u.transpose()*grad;
    const Eigen::Matrix3d C=F.transpose()*F;
    constexpr int pairs[6][2]={{0,0},{1,1},{2,2},{1,2},{0,2},{0,1}};
    for (int m=0;m<6;++m) {
        const int i=pairs[m][0],j=pairs[m][1];
        r.E[m]=i==j?0.5*(C(i,j)-1):C(i,j);
        for (int a=0;a<8;++a) for(int d=0;d<3;++d)
            r.B[24*m+3*a+d]=i==j?F(d,i)*grad(a,i):F(d,i)*grad(a,j)+F(d,j)*grad(a,i);
    }
    Eigen::Matrix3d stress;
    stress<<c.S[0],c.S[5],c.S[4],c.S[5],c.S[1],c.S[3],c.S[4],c.S[3],c.S[2];
    const Mat83 gs=grad*stress;
    const Eigen::Matrix<double,8,8> G=gs*grad.transpose();
    r.G.fill(0.);
    for (int a=0;a<8;++a) for (int b=0;b<8;++b) for (int d=0;d<3;++d)
        r.G[(3*a+d)*24+3*b+d]=G(a,b);
}

void unified(const Case& c, Result& r) {
    static solid_bench_detail::UnifiedSolid kernel;
    kernel.run(c.X,c.u,c.xi,c.S,r.E,r.B,r.G,r.det);
}

void check(double a,double b,double& error) {
    if (!std::isfinite(a)||!std::isfinite(b)) throw std::runtime_error("nonfinite output");
    error=std::max(error,std::abs(a-b));
    if (std::abs(a-b)>1e-10*(1+std::max(std::abs(a),std::abs(b))))
        throw std::runtime_error("componentwise output mismatch");
}

void compare(const Result& a,const Result& b,std::array<double,4>& error) {
    for (std::size_t i=0;i<a.E.size();++i) check(a.E[i],b.E[i],error[0]);
    for (std::size_t i=0;i<a.B.size();++i) check(a.B[i],b.B[i],error[1]);
    for (std::size_t i=0;i<a.G.size();++i) check(a.G[i],b.G[i],error[2]);
    check(a.det,b.det,error[3]);
}

double consume(const Result& r,std::size_t i) {
#if defined(__GNUC__) || defined(__clang__)
    asm volatile("" : : "g"(&r) : "memory");
#endif
    return r.E[i%6]+r.B[i%144]+r.G[(i%8)*75]+r.det;
}

using Path=void(*)(const Case&,Result&);
std::pair<double,double> measure(Path fn,const std::array<Case,ncases>& c,std::size_t n) {
    Result out;
    double sum=0.;
    for (std::size_t i=0;i<1024;++i) { fn(c[i%ncases],out);sum+=consume(out,i); }
    if (!std::isfinite(sum)) throw std::runtime_error("nonfinite warmup");
    sum=0.;
    const auto start=std::chrono::steady_clock::now();
    for (std::size_t i=0;i<n;++i) { fn(c[i%ncases],out);sum+=consume(out,i); }
    const auto stop=std::chrono::steady_clock::now();
    return {std::chrono::duration<double,std::nano>(stop-start).count()/double(n),sum};
}

} // namespace solid_compare

int main(int argc,char** argv) {
    using namespace solid_compare;
    try {
        if (argc>2) throw std::runtime_error("usage: expression_solid [iterations]");
        std::size_t n=100000;
        if (argc==2) {
            const std::string arg=argv[1];
            if (arg.empty()||arg.find_first_not_of("0123456789")!=std::string::npos)
                throw std::runtime_error("iterations must be a positive integer");
            n=std::stoull(arg);
            if (!n) throw std::runtime_error("iterations must be a positive integer");
        }
        Eigen::setNbThreads(1);
        const auto c=cases();
#ifdef FEM_EXPRESSION_COMPARE_LEGACY
        constexpr std::array names{"eigen_fused","expression_unified","expression_fused"};
        constexpr std::array<Path,3> paths{eigen,unified,legacy};
#else
        constexpr std::array names{"eigen_fused","expression_unified"};
        constexpr std::array<Path,2> paths{eigen,unified};
#endif
        std::cout<<"C3D8 standalone IP benchmark FP64 single thread\n"
                 <<"iterations="<<n<<" cases="<<ncases<<" repeats="<<repeats
                 <<" unified_nodes="<<solid_bench_detail::UnifiedSolid::graph_nodes()
                 <<" unified_bytes="<<solid_bench_detail::UnifiedSolid::storage_bytes()
                 <<" unified_dense_bytes="<<solid_bench_detail::UnifiedSolid::dense_storage_bytes()
                 <<" unified_recipes="<<solid_bench_detail::UnifiedSolid::numerical_recipes()
                 <<" unified_terms="<<solid_bench_detail::UnifiedSolid::contraction_terms()<<'\n';
        for (std::size_t p=0;p<paths.size();++p) {
            std::array<double,4> err{};
            for (const auto& x:c) {
                Result ref,out;eigen(x,ref);paths[p](x,out);compare(ref,out,err);
            }
            std::cout<<"PASS "<<names[p]<<" max_abs_error E/B/G/det:";
            for (double v:err) std::cout<<' '<<std::scientific<<v;
            std::cout<<'\n';
        }
        std::array<std::array<double,repeats>,paths.size()> times{};
        for (std::size_t r=0;r<repeats;++r) {
            std::array<double,paths.size()> sums{};
            for (std::size_t j=0;j<paths.size();++j) {
                const auto p=(j+r)%paths.size();
                const auto [t,sum]=measure(paths[p],c,n);
                times[p][r]=t;sums[p]=sum;
                std::cout<<"round="<<r+1<<' '<<names[p]<<" ns/ip="<<std::fixed<<std::setprecision(2)<<t
                         <<" checksum="<<std::setprecision(12)<<sum<<'\n';
            }
            for (auto sum:sums) { double err=0.;check(sum,sums[0],err); }
        }
        for (auto& t:times) std::sort(t.begin(),t.end());
        std::cout<<"MEDIAN (lower is better)\n";
        for (std::size_t p=0;p<paths.size();++p)
            std::cout<<names[p]<<" ns/ip="<<std::fixed<<std::setprecision(2)<<times[p][repeats/2]
                     <<" min="<<times[p].front()<<" max="<<times[p].back()
                     <<" relative_to_eigen="<<times[p][repeats/2]/times[0][repeats/2]<<"x\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';return 1;
    }
}
