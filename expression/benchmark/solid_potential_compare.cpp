#include "solid_potential.h"
#include <Eigen/Dense>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace solid_potential {
using Row83=Eigen::Matrix<double,8,3,Eigen::RowMajor>;
using Row6=Eigen::Matrix<double,6,6,Eigen::RowMajor>;
using Mat83=Eigen::Matrix<double,8,3>;
using Mat3=Eigen::Matrix3d;
using Mat624=Eigen::Matrix<double,6,24>;
using Vec6=Eigen::Matrix<double,6,1>;
using Vec24=Eigen::Matrix<double,24,1>;
using Mat24=Eigen::Matrix<double,24,24>;
using solid_full::signs;
using solid_full::points;

// An anisotropic nonlinear potential with a dense symmetric quadratic part:
// psi(E)=1/2 E^T C0 E + beta/4 (E^T E)^2.
template<int Beta>
Response reference_material(const Strain& e,const solid_full::Material& c0) {
    double r=0.;
    for (double x:e) r+=x*x;
    Response result{};
    result.energy=0.25*Beta*r*r;
    for (int i=0;i<6;++i) {
        double base=0.;
        for (int j=0;j<6;++j) {
            base+=c0[6*i+j]*e[j];
            result.tangent[6*i+j]=c0[6*i+j]+Beta*(2*e[i]*e[j]+(i==j?r:0.));
        }
        result.energy+=0.5*e[i]*base;
        result.stress[i]=base+Beta*r*e[i];
    }
    return result;
}

template<int Beta>
Response material(const Strain& e,const solid_full::Material& c0) {
    return evaluate_material(e,c0,Beta);
}

double eigen(const Case& c,MaterialLaw law,Force& force,Stiffness& stiffness) {
    const Eigen::Map<const Row83> X(c.X.data()),u(c.u.data());
    Vec24 f=Vec24::Zero();
    Mat24 K=Mat24::Zero();
    double energy=0.;
    for (const auto& xi:points) {
        Mat83 D;
        for (int a=0;a<8;++a) for (int i=0;i<3;++i) {
            const int j=(i+1)%3,k=(i+2)%3;
            D(a,i)=0.125*signs[a][i]*(1+signs[a][j]*xi[j])*(1+signs[a][k]*xi[k]);
        }
        const Mat3 J=X.transpose()*D;
        const double omega=J.determinant();
        const Mat83 G=D*J.inverse();
        const Mat3 F=Mat3::Identity()+u.transpose()*G;
        const Mat3 E=0.5*(F.transpose()*F-Mat3::Identity());
        const Strain e{E(0,0),E(1,1),E(2,2),2*E(1,2),2*E(0,2),2*E(0,1)};
        const auto m=law(e,c.C);
        energy+=omega*m.energy;
        const Eigen::Map<const Vec6> s(m.stress.data());
        const Eigen::Map<const Row6> C(m.tangent.data());
        Mat3 S;
        S<<s[0],s[5],s[4],s[5],s[1],s[3],s[4],s[3],s[2];
        Mat624 B;
        for (int a=0;a<8;++a) for (int p=0;p<3;++p) {
            const auto j=3*a+p;
            B(0,j)=F(p,0)*G(a,0);
            B(1,j)=F(p,1)*G(a,1);
            B(2,j)=F(p,2)*G(a,2);
            B(3,j)=F(p,1)*G(a,2)+F(p,2)*G(a,1);
            B(4,j)=F(p,0)*G(a,2)+F(p,2)*G(a,0);
            B(5,j)=F(p,0)*G(a,1)+F(p,1)*G(a,0);
        }
        f.noalias()+=omega*B.transpose()*s;
        const Mat624 CB=C*B;
        K.noalias()+=omega*B.transpose()*CB;
        const Mat83 GS=G*S;
        const Eigen::Matrix<double,8,8> Q=GS*G.transpose();
        for (int a=0;a<8;++a) for (int b=0;b<8;++b)
            for (int d=0;d<3;++d) K(3*a+d,3*b+d)+=omega*Q(a,b);
    }
    Eigen::Map<Vec24>(force.data())=f;
    Eigen::Map<Mat24>(stiffness.data())=K;
    return energy;
}

struct Input { Case c;MaterialLaw law,reference; };
constexpr std::size_t ncases=64,repeats=7;
std::array<Input,ncases> cases() {
    std::array<Input,ncases> result{};
    for (std::size_t i=0;i<ncases;++i) {
        auto& [c,law,reference]=result[i];
        law=i%2?material<2>:material<5>;
        reference=i%2?reference_material<2>:reference_material<5>;
        for (int a=0;a<8;++a) for (int d=0;d<3;++d) {
            c.X[3*a+d]=signs[a][d]+0.08*std::sin(3*a+d+0.31*i);
            c.u[3*a+d]=0.12*std::cos(3*a+d+0.27*i);
        }
        for (int a=0;a<6;++a) for (int b=0;b<6;++b)
            c.C[6*a+b]=(a==b?3.+0.3*a:0.)+0.15+0.07*std::sin((a+1)*(b+1)+0.2*i);
    }
    return result;
}
template<std::size_t N>
double error(const std::array<double,N>& a,const std::array<double,N>& b) {
    double e=0.;
    for (std::size_t i=0;i<N;++i) {
        if (!std::isfinite(a[i]) || !std::isfinite(b[i]) ||
            std::abs(a[i]-b[i])>1e-10*(1.+std::abs(a[i])))
            throw std::runtime_error("nonlinear potential mismatch");
        e=std::max(e,std::abs(a[i]-b[i]));
    }
    return e;
}
using Path=double(*)(const Case&,MaterialLaw,Force&,Stiffness&);
std::pair<double,double> measure(Path fn,const std::array<Input,ncases>& cases,std::size_t n,bool reference) {
    Force f;Stiffness K;
    for (std::size_t i=0;i<128;++i) fn(cases[i%ncases].c,reference?cases[i%ncases].reference:cases[i%ncases].law,f,K);
    double sum=0.;
    const auto start=std::chrono::steady_clock::now();
    for (std::size_t i=0;i<n;++i) {
        const auto& x=cases[i%ncases];
        const double energy=fn(x.c,reference?x.reference:x.law,f,K);
#if defined(__GNUC__) || defined(__clang__)
        asm volatile("" : : "g"(&f),"g"(&K) : "memory");
#endif
        sum+=energy+f[i%24]+K[(i*37)%576];
    }
    return {std::chrono::duration<double,std::nano>(std::chrono::steady_clock::now()-start).count()/double(n),sum};
}
} // namespace solid_potential

int main(int argc,char** argv) {
    using namespace solid_potential;
    try {
        if (argc>2) throw std::runtime_error("usage: expression_solid_potential [elements]");
        const auto n=argc==2?std::stoull(argv[1]):100000;
        Eigen::setNbThreads(1);
        const auto inputs=cases();
        std::cout<<"C3D8 nonlinear potential: energy, force and tangent FP64 single thread\n"
                 <<"elements="<<n<<" cases="<<ncases<<" materials=2 IP/element=8 repeats="<<repeats<<'\n';
        graph_stats();
        double errE=0.,errF=0.,errK=0.,directionF=0.,directionK=0.;
        double symE=0.,symF=0.,symK=0.,symDirectionF=0.,symDirectionK=0.;
        for (const auto& [c,law,reference]:inputs) {
            Force refF,f,plusF,minusF,fs;Stiffness refK,K,temp,Ks;
            const double refE=eigen(c,reference,refF,refK);
            const double E=element(c,law,f,K);
            errE=std::max(errE,error(std::array{refE},std::array{E}));
            errF=std::max(errF,error(refF,f));
            errK=std::max(errK,error(refK,K));
            const double Es=element_symmetric(c,law,fs,Ks);
            symE=std::max(symE,error(std::array{refE},std::array{Es}));
            symF=std::max(symF,error(refF,fs));
            symK=std::max(symK,error(refK,Ks));
            auto plus=c,minus=c;
            Vec24 v;
            constexpr double h=1e-6;
            for (int i=0;i<24;++i) {v[i]=std::sin(0.7*(i+1));plus.u[i]+=h*v[i];minus.u[i]-=h*v[i];}
            const double ep=eigen(plus,reference,plusF,temp),em=eigen(minus,reference,minusF,temp);
            const double analyticF=Eigen::Map<const Vec24>(f.data()).dot(v);
            directionF=std::max(directionF,std::abs((ep-em)/(2*h)-analyticF)/std::max(1.,std::abs(analyticF)));
            const Vec24 numK=(Eigen::Map<const Vec24>(plusF.data())-Eigen::Map<const Vec24>(minusF.data()))/(2*h);
            const Vec24 analyticK=Eigen::Map<const Mat24>(K.data())*v;
            directionK=std::max(directionK,(numK-analyticK).norm()/std::max(1.,analyticK.norm()));
            const double analyticFs=Eigen::Map<const Vec24>(fs.data()).dot(v);
            symDirectionF=std::max(symDirectionF,std::abs((ep-em)/(2*h)-analyticFs)/std::max(1.,std::abs(analyticFs)));
            const Vec24 analyticKs=Eigen::Map<const Mat24>(Ks.data())*v;
            symDirectionK=std::max(symDirectionK,(numK-analyticKs).norm()/std::max(1.,analyticKs.norm()));
        }
        if (!(directionF<1e-7 && directionK<1e-7 && symDirectionF<1e-7 && symDirectionK<1e-7)) throw std::runtime_error("potential derivative mismatch");
        std::cout<<std::scientific<<"PASS energy/force/tangent max abs error="<<errE<<' '<<errF<<' '<<errK
                 <<"\nPASS energy directional gradient="<<directionF<<" force directional tangent="<<directionK<<'\n';
        std::cout<<"PASS symmetric energy/force/tangent max abs error="<<symE<<' '<<symF<<' '<<symK
                 <<"\nPASS symmetric energy directional gradient="<<symDirectionF
                 <<" force directional tangent="<<symDirectionK<<'\n';
        if (!n) return 0;
        constexpr std::array<Path,3> paths{eigen,element,element_symmetric};
        constexpr std::array names{"eigen_fused","expression_potential","expression_potential_symmetric"};
        std::array<std::array<double,repeats>,paths.size()> times{};
        for (std::size_t r=0;r<repeats;++r) {
            std::array<double,paths.size()> sums{};
            for (std::size_t j=0;j<paths.size();++j) {
                const auto p=(j+r)%paths.size();
                const auto [t,s]=measure(paths[p],inputs,n,p==0);
                times[p][r]=t;sums[p]=s;
                std::cout<<std::fixed<<std::setprecision(2)<<"round="<<r+1<<' '<<names[p]<<" ns/element="<<t
                         <<" ns/ip="<<t/8<<" checksum="<<std::setprecision(12)<<s<<'\n';
            }
            for (double s:sums)
                if (!std::isfinite(s) || !std::isfinite(sums[0]) || std::abs(sums[0]-s)>1e-9*(1.+std::abs(sums[0])))
                    throw std::runtime_error("checksum mismatch");
        }
        for (std::size_t p=0;p<paths.size();++p) {
            std::sort(times[p].begin(),times[p].end());
            std::cout<<names[p]<<" median ns/element="<<times[p][repeats/2]<<'\n';
        }
    } catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
