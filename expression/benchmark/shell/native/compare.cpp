#define FEM_KINEMATIC_QUANTITIES_BENCHMARK
#define main unused_legacy_benchmark_main
#include "../compare.cpp"
#undef main
#include "bridge.h"
#include <memory>

namespace shell_potential {
using NativeHandle=std::unique_ptr<void,decltype(&native_destroy)>;
NativeHandle prepare_native_case(const Case& c) {
    NativePoint points[8];
    for(int i=0;i<8;++i) {
        const auto& p=c.points[i];
        auto& g=points[i];
        g.r=p.r;g.s=p.s;g.w=p.w;
        std::copy_n(p.n.data(),4,g.n);
        std::copy_n(p.nr.data(),4,g.nr);
        std::copy_n(p.ns.data(),4,g.ns);
        std::copy_n(p.na.data(),4,g.na);
        std::copy_n(p.nb.data(),4,g.nb);
        std::copy_n(p.basis.data(),9,g.basis);
        const Mat<2,2> invJ=p.local.block<2,2>(6,6);
        std::copy_n(invJ.data(),4,g.invJ);
    }
    return NativeHandle(native_prepare(c.X.data(),c.D.data(),c.C.data(),points),native_destroy);
}
void eval_native(const NativeHandle& handle,const V24& q,Result& out) {
    std::array<double,32> E;
    std::array<double,768> B;
    native_evaluate(handle.get(),q.data(),E.data(),B.data(),out.f.data(),out.K.data());
    for(int ip=0;ip<4;++ip) {
        out.E[ip]=Eigen::Map<const V8>(E.data()+8*ip);
        out.B[ip]=Eigen::Map<const Bmat>(B.data()+192*ip);
    }
    out.energy=0.; // production element does not compute potential energy
}
}

int main(int argc,char** argv) {
    using namespace shell_potential;
    try {
        const std::size_t n=argc==2?std::stoull(argv[1]):20000;
        Eigen::setNbThreads(1);
        std::array<Case,count> cases;
        std::vector<NativeHandle> native;
        for(int i=0;i<count;++i) {
            cases[i]=make_case(i);
            native.push_back(prepare_native_case(cases[i]));
        }
        constexpr std::array names{"master_frt_numeric","quantity_tying","quantity_combined","eigen_cached"};
        auto eval=[&](int path,int i,const V24& q,Result& out) {
            if(path==0) eval_native(native[i],q,out);
            else if(path==1) evaluate_quantity_tying(cases[i],q,out);
            else if(path==2) evaluate_quantity_combined(cases[i],q,out);
            else evaluate_reference_cached(cases[i],q,out);
        };
        double e=0,b=0,f=0,k=0,directional=0;
        for(int i=0;i<count;++i) {
            const auto& q=cases[i].q;
            Result a,c,plus,minus;
            eval(0,i,q,a);
            for(int path=1;path<4;++path) {
                eval(path,i,q,c);
                for(int ip=0;ip<4;++ip) {
                    e=std::max(e,check(a.E[ip],c.E[ip]));
                    b=std::max(b,check(a.B[ip],c.B[ip]));
                }
                f=std::max(f,check(a.f,c.f));k=std::max(k,check(a.K,c.K));
            }
            V24 v;for(int j=0;j<24;++j)v(j)=std::sin(.7*j+.4);v.normalize();
            constexpr double h=1e-6;
            eval(0,i,q+h*v,plus);eval(0,i,q-h*v,minus);
            directional=std::max(directional,((plus.f-minus.f)/(2*h)-a.K*v).norm()/(1.+(a.K*v).norm()));
        }
        if(!(directional<2e-7))throw std::runtime_error("native directional tangent mismatch");
        std::cout<<"PASS master vs quantities E/B/force/K max abs: "<<e<<" "<<b<<" "<<f<<" "<<k
                 <<"\nPASS native force directional tangent="<<directional<<"\n";
        if(!n)return 0;
        std::cout<<"MITC4FRT master numerical kernel vs KinematicQuantity FP64 single thread\n"
                 <<"elements="<<n<<" cases="<<count<<" IP/element=4 tying=4 repeats="<<repeats<<"\n";
        std::array<std::array<double,repeats>,4> times{};
        for(int r=0;r<repeats;++r) {
            std::array<double,4> sums{};
            for(int j=0;j<4;++j) {
                int path=(r+j)%4; Result out;
                for(int i=0;i<128;++i)eval(path,i%count,cases[i%count].q,out);
                auto start=std::chrono::steady_clock::now(); double sum=0.;
                for(std::size_t i=0;i<n;++i) {
                    int c=i%count;eval(path,c,cases[c].q,out);
#if defined(__GNUC__) || defined(__clang__)
                    asm volatile("" : : "g"(&out) : "memory");
#endif
                    sum+=out.E[i%4](i%8)+out.B[i%4](i%8,i%24)+out.f(i%24)+out.K(i%24,(i/24)%24);
                }
                times[path][r]=std::chrono::duration<double,std::nano>(std::chrono::steady_clock::now()-start).count()/double(n);
                sums[path]=sum;
                std::cout<<std::fixed<<std::setprecision(2)<<"round="<<r+1<<" "<<names[path]<<" ns/element="<<times[path][r]
                         <<" checksum="<<std::setprecision(12)<<sum<<"\n";
            }
            for(int i=1;i<4;++i)if(!std::isfinite(sums[i])||std::abs(sums[i]-sums[0])>1e-9*(1.+std::abs(sums[0])))
                throw std::runtime_error("checksum mismatch");
        }
        for(int i=0;i<4;++i) {
            std::sort(times[i].begin(),times[i].end());
            std::cout<<names[i]<<" median ns/element="<<times[i][repeats/2]<<"\n";
        }
    } catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
