#include "../../src/benchmark/solid_full_unified.h"
#include <Eigen/Dense>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#ifdef FEM_FULL_SOLID_NATIVE
#include "../../src/model/solid/c3d8.h"
#endif

namespace solid_full {
using Mat83 = Eigen::Matrix<double,8,3>;
using Row83 = Eigen::Matrix<double,8,3,Eigen::RowMajor>;
using Mat3 = Eigen::Matrix3d;
using Mat6 = Eigen::Matrix<double,6,6>;
using Row6 = Eigen::Matrix<double,6,6,Eigen::RowMajor>;
using Vec6 = Eigen::Matrix<double,6,1>;
using Mat624 = Eigen::Matrix<double,6,24>;
using Mat24 = Eigen::Matrix<double,24,24>;
using Vec24 = Eigen::Matrix<double,24,1>;
constexpr std::size_t ncases=64,repeats=7;

std::array<Case,ncases> cases() {
    std::array<Case,ncases> result{};
    for (std::size_t i=0;i<ncases;++i) {
        auto& c=result[i];
        for (int a=0;a<8;++a) for (int d=0;d<3;++d) {
            c.X[3*a+d]=signs[a][d]+0.08*std::sin(3*a+d+0.31*i);
            c.u[3*a+d]=0.12*std::cos(3*a+d+0.27*i);
        }
        // Diagonally dominant, fully populated C. Half the cases intentionally
        // have unequal C_ij and C_ji to catch accidental symmetry assumptions.
        for (int a=0;a<6;++a) for (int b=0;b<6;++b) {
            double v=0.15+0.07*std::sin(double((a+1)*(b+1))+0.2*i);
            if (i%2 && a!=b) v+=0.012*(a-b);
            c.C[6*a+b]=(a==b ? 3.+0.3*a : 0.)+v;
        }
    }
    return result;
}

// Standalone reproduction of the production C3D8 shape_derivative,
// SolidElement::jacobian and total-Lagrangian kinematics. Keep the same
// column-major fixed-size matrices and repeated reference/current mappings.
Mat83 shape_derivative(double r,double s,double t) {
    const double rp=r+1,sp=s+1,tp=t+1,rm=r-1,sm=s-1,tm=t-1;
    Eigen::Matrix<double,8,4> factors;
    for (int n=0;n<8;++n) {
        factors(n,0)=(n==0||n==2||n==5||n==7)?-1.:1.;
        factors(n,1)=((n+1)/2)%2==1?rp:rm;
        factors(n,2)=(n/2)%2==1?sp:sm;
        factors(n,3)=n>=4?tp:tm;
    }
    Mat83 derivative;
    for (int n=0;n<8;++n) {
        derivative(n,0)=factors(n,0)*factors(n,2)*factors(n,3);
        derivative(n,1)=factors(n,0)*factors(n,1)*factors(n,3);
        derivative(n,2)=factors(n,0)*factors(n,1)*factors(n,2);
    }
    derivative*=0.125;
    return derivative;
}
Mat3 jacobian(const Mat83& X,const std::array<double,3>& xi) {
    const Mat83 dN=shape_derivative(xi[0],xi[1],xi[2]);
    Mat3 J;
    for (int m=0;m<3;++m) for (int n=0;n<3;++n) {
        double value=0.;
        for (int k=0;k<8;++k) value+=X(k,n)*dN(k,m);
        J(m,n)=value;
    }
    return J;
}
void positive(double det) {
    if (!(det>0.)) throw std::runtime_error("non-positive solid Jacobian");
}
struct Kinematics {
    Mat83 grad;
    Mat3 F;
    Mat624 B;
    Vec6 E;
    double det;
};
void strain_and_B(Kinematics& k) {
    const auto& F=k.F;
    const auto& g=k.grad;
    const Mat3 E=0.5*(F.transpose()*F-Mat3::Identity());
    k.E << E(0,0),E(1,1),E(2,2),2*E(1,2),2*E(0,2),2*E(0,1);
    for (int a=0;a<8;++a) for (int p=0;p<3;++p) {
        const int col=3*a+p;
        k.B(0,col)=F(p,0)*g(a,0);
        k.B(1,col)=F(p,1)*g(a,1);
        k.B(2,col)=F(p,2)*g(a,2);
        k.B(3,col)=F(p,1)*g(a,2)+F(p,2)*g(a,1);
        k.B(4,col)=F(p,2)*g(a,0)+F(p,0)*g(a,2);
        k.B(5,col)=F(p,0)*g(a,1)+F(p,1)*g(a,0);
    }
}
Kinematics native_kinematics(const Mat83& X,const Mat83& current,const std::array<double,3>& xi) {
    Kinematics k;
#ifdef FEM_FULL_SOLID_NATIVE
    static fem::model::C3D8 element(0,std::array<fem::Index,8>{0,1,2,3,4,5,6,7});
    k.grad=element.shape_derivatives_reference(X,xi[0],xi[1],xi[2],k.det);
    k.F=element.deformation_gradient(X,current,xi[0],xi[1],xi[2]);
    k.B=element.green_lagrange_strain_displacement(k.grad,k.F);
    k.E=fem::DeformationGradient(k.F).green_lagrange().voigt();
#else
    const Mat83 dN=shape_derivative(xi[0],xi[1],xi[2]);
    const Mat3 J0=jacobian(X,xi);
    k.det=J0.determinant();
    positive(k.det);
    k.grad=(J0.inverse()*dN.transpose()).transpose();
    const Mat3 Jref=jacobian(X,xi),Jcur=jacobian(current,xi);
    positive(Jref.determinant());
    positive(Jcur.determinant());
    k.F=Jcur.transpose()*Jref.inverse().transpose();
    positive(k.F.determinant());
    strain_and_B(k);
#endif
    return k;
}
Mat3 stress_tensor(const Vec6& S) {
#ifdef FEM_FULL_SOLID_NATIVE
    return fem::PK2Stress(S).tensor();
#else
    Mat3 stress;
    stress<<S[0],S[5],S[4],S[5],S[1],S[3],S[4],S[3],S[2];
    return stress;
#endif
}

// Production element_solid_compute.ipp assembly, with prescribed C and
// S=C E in place of a material object, no thermal strain or history.
// Weight is 1 at each of the eight C3D8 Gauss points.
void native_add(Mat24& K,const Mat83& X,const Mat83& current,const Mat6& C,
                const std::array<double,3>& xi) {
    const auto k=native_kinematics(X,current,xi);
    const Vec6 S=C*k.E;
    K.noalias() += k.det * k.B.transpose() * C * k.B;
    const Mat3 stress=stress_tensor(S);
    for (int a=0;a<8;++a) {
        const Eigen::Vector3d dNa=k.grad.row(a).transpose();
        for (int b=0;b<8;++b) {
            const Eigen::Vector3d dNb=k.grad.row(b).transpose();
            const double value=k.det*dNa.dot(stress*dNb);
            for (int d=0;d<3;++d) K(3*a+d,3*b+d)+=value;
        }
    }
}
void native(const Case& c,Stiffness& out) {
    const Mat83 X=Eigen::Map<const Row83>(c.X.data()),u=Eigen::Map<const Row83>(c.u.data());
    const Mat83 current=X+u;
    const Mat6 C=Eigen::Map<const Row6>(c.C.data());
    Mat24 K=Mat24::Zero();
    for (const auto& xi:points) native_add(K,X,current,C,xi);
    Eigen::Map<Mat24>(out.data())=K;
}
Kinematics fused_kinematics(const Mat83& X,const Mat83& u,const std::array<double,3>& xi) {
    Kinematics k;
    const Mat83 dN=shape_derivative(xi[0],xi[1],xi[2]);
    const Mat3 J=X.transpose()*dN;
    k.det=J.determinant();
    k.grad=dN*J.inverse();
    k.F=Mat3::Identity()+u.transpose()*k.grad;
    strain_and_B(k);
    return k;
}
void eigen_fused(const Case& c,Stiffness& out) {
    const Mat83 X=Eigen::Map<const Row83>(c.X.data()),u=Eigen::Map<const Row83>(c.u.data());
    const Mat6 C=Eigen::Map<const Row6>(c.C.data());
    Mat24 K=Mat24::Zero();
    for (const auto& xi:points) {
        const auto k=fused_kinematics(X,u,xi);
        const Vec6 S=C*k.E;
        const Mat624 CB=C*k.B;
        K.noalias() += k.det * k.B.transpose()*CB;
        const Mat83 gs=k.grad*stress_tensor(S);
        const Eigen::Matrix<double,8,8> G=gs*k.grad.transpose();
        for (int a=0;a<8;++a) for (int b=0;b<8;++b) for (int d=0;d<3;++d)
            K(3*a+d,3*b+d)+=k.det*G(a,b);
    }
    Eigen::Map<Mat24>(out.data())=K;
}
Vec24 internal_force(const Case& c) {
    const Mat83 X=Eigen::Map<const Row83>(c.X.data()),u=Eigen::Map<const Row83>(c.u.data());
    const Mat6 C=Eigen::Map<const Row6>(c.C.data());
    Vec24 f=Vec24::Zero();
    for (const auto& xi:points) {
        const auto k=fused_kinematics(X,u,xi);
        f.noalias()+=k.det*k.B.transpose()*(C*k.E);
    }
    return f;
}

double compare(const Stiffness& ref,const Stiffness& out) {
    double error=0.;
    for (std::size_t i=0;i<out.size();++i) {
        if (!std::isfinite(out[i]) || !std::isfinite(ref[i]) ||
            std::abs(ref[i]-out[i])>1e-10*(1.+std::abs(ref[i])))
            throw std::runtime_error("full tangent mismatch at coefficient "+std::to_string(i));
        error=std::max(error,std::abs(ref[i]-out[i]));
    }
    return error;
}
using Path=void(*)(const Case&,Stiffness&);
double consume(const Stiffness& K,std::size_t i) {
#if defined(__GNUC__) || defined(__clang__)
    asm volatile("" : : "g"(&K) : "memory");
#endif
    return K[(i*37)%K.size()]+K[(i*73+1)%K.size()];
}
std::pair<double,double> measure(Path fn,const std::array<Case,ncases>& c,std::size_t n) {
    Stiffness K;
    for (std::size_t i=0;i<128;++i) { fn(c[i%ncases],K); if (!std::isfinite(consume(K,i))) throw std::runtime_error("nonfinite warmup"); }
    double sum=0.;
    const auto start=std::chrono::steady_clock::now();
    for (std::size_t i=0;i<n;++i) { fn(c[i%ncases],K);sum+=consume(K,i); }
    return {std::chrono::duration<double,std::nano>(std::chrono::steady_clock::now()-start).count()/double(n),sum};
}
} // namespace solid_full

int main(int argc,char** argv) {
    using namespace solid_full;
    try {
        if (argc>2) throw std::runtime_error("usage: expression_solid_full [elements]");
        std::size_t n=100000;
        if (argc==2) {
            const std::string arg=argv[1];
            if (arg.empty()||arg.find_first_not_of("0123456789")!=std::string::npos)
                throw std::runtime_error("elements must be a nonnegative integer");
            n=std::stoull(arg);
        }
        Eigen::setNbThreads(1);
        const auto c=cases();
#ifdef FEM_FULL_SOLID_NATIVE
        constexpr auto native_name="femaster_native";
#else
        constexpr auto native_name="femaster_reproduced";
#endif
#ifdef FEM_FULL_SOLID_SSA
        constexpr std::array names{native_name,"eigen_fused","expression_unified","expression_ssa","expression_ssa_scheduled","expression_ssa_hybrid","expression_ssa_hybrid_fused"};
        constexpr std::array<Path,7> paths{native,eigen_fused,unified,ssa,ssa_scheduled,ssa_hybrid,ssa_hybrid_fused};
#else
        constexpr std::array names{native_name,"eigen_fused","expression_unified"};
        constexpr std::array<Path,3> paths{native,eigen_fused,unified};
#endif
        std::cout<<"C3D8 full-element Green-Lagrange tangent FP64 single thread\n"
                 <<"elements="<<n<<" cases="<<ncases<<" IP/element=8 repeats="<<repeats
                 <<" dense_C_entries=36 unified_nodes="<<graph_nodes()<<" unified_bytes="<<storage_bytes()
                 <<" unified_recipes="<<numerical_recipes()<<" unified_terms="<<contraction_terms()<<'\n';
#ifdef FEM_FULL_SOLID_SSA
        std::cout<<"ssa_nodes="<<ssa_nodes()<<" ssa_arithmetic="<<ssa_arithmetic()
                 <<" ssa_output_additions="<<ssa_stores()<<" ssa_schedule_groups="<<ssa_schedule_groups()<<'\n';
        std::cout<<"hybrid_products="<<hybrid_products()<<" hybrid_scalar_arithmetic="<<hybrid_scalar_arithmetic()
                 <<" hybrid_matrix_arithmetic="<<hybrid_matrix_arithmetic()<<'\n';
        std::cout<<"fused_epilogues="<<fused_epilogues()<<" fused_scalar_arithmetic="<<fused_scalar_arithmetic()
                 <<" fused_epilogue_arithmetic="<<fused_epilogue_arithmetic()<<'\n';
        double ssa_ip_error=0.,scheduled_ip_error=0.,hybrid_ip_error=0.,fused_ip_error=0.;
#endif
        double ip_error=0.;
        for (const auto& x:c) for (const auto& xi:points) {
            Stiffness ref,out;
            const Mat83 X=Eigen::Map<const Row83>(x.X.data());
            const Mat83 current=X+Eigen::Map<const Row83>(x.u.data());
            const Mat6 C=Eigen::Map<const Row6>(x.C.data());
            Mat24 K=Mat24::Zero();
            native_add(K,X,current,C,xi);
            Eigen::Map<Mat24>(ref.data())=K;
            unified_ip(x,xi,out);
            ip_error=std::max(ip_error,compare(ref,out));
#ifdef FEM_FULL_SOLID_SSA
            ssa_ip(x,xi,out);
            ssa_ip_error=std::max(ssa_ip_error,compare(ref,out));
            ssa_scheduled_ip(x,xi,out);
            scheduled_ip_error=std::max(scheduled_ip_error,compare(ref,out));
            ssa_hybrid_ip(x,xi,out);
            hybrid_ip_error=std::max(hybrid_ip_error,compare(ref,out));
            ssa_hybrid_fused_ip(x,xi,out);
            fused_ip_error=std::max(fused_ip_error,compare(ref,out));
#endif
        }
        std::cout<<"PASS IP tangent max_abs_error="<<std::scientific<<ip_error<<'\n';
#ifdef FEM_FULL_SOLID_SSA
        std::cout<<"PASS SSA IP tangent max_abs_error="<<ssa_ip_error<<'\n';
        std::cout<<"PASS scheduled SSA IP tangent max_abs_error="<<scheduled_ip_error<<'\n';
        std::cout<<"PASS hybrid SSA IP tangent max_abs_error="<<hybrid_ip_error<<'\n';
        std::cout<<"PASS fused hybrid SSA IP tangent max_abs_error="<<fused_ip_error<<'\n';
#endif
        for (std::size_t p=0;p<paths.size();++p) {
            double error=0.;
            for (const auto& x:c) {
                Stiffness ref,out;
                native(x,ref);paths[p](x,out);
                error=std::max(error,compare(ref,out));
            }
            std::cout<<"PASS "<<names[p]<<" full K max_abs_error="<<error<<'\n';
        }
        // Independent directional check of the force derivative (including a
        // non-symmetric material). This catches missing geometric stiffness.
        double directional_error=0.;
#ifdef FEM_FULL_SOLID_SSA
        double ssa_directional_error=0.,scheduled_directional_error=0.,hybrid_directional_error=0.,fused_directional_error=0.;
#endif
        for (const auto& x:c) {
            constexpr double h=1e-6;
            Vec24 v;
            auto plus=x,minus=x;
            for (int i=0;i<24;++i) { v[i]=std::sin(0.7*(i+1));plus.u[i]+=h*v[i];minus.u[i]-=h*v[i]; }
            Stiffness K; unified(x,K);
            const Vec24 numerical=(internal_force(plus)-internal_force(minus))/(2*h);
            const Vec24 analytical=Eigen::Map<const Mat24>(K.data())*v;
            directional_error=std::max(directional_error,(numerical-analytical).norm()/std::max(1.,analytical.norm()));
#ifdef FEM_FULL_SOLID_SSA
            ssa(x,K);
            const Vec24 ssa_analytical=Eigen::Map<const Mat24>(K.data())*v;
            ssa_directional_error=std::max(ssa_directional_error,
                (numerical-ssa_analytical).norm()/std::max(1.,ssa_analytical.norm()));
            ssa_scheduled(x,K);
            const Vec24 scheduled_analytical=Eigen::Map<const Mat24>(K.data())*v;
            scheduled_directional_error=std::max(scheduled_directional_error,
                (numerical-scheduled_analytical).norm()/std::max(1.,scheduled_analytical.norm()));
            ssa_hybrid(x,K);
            const Vec24 hybrid_analytical=Eigen::Map<const Mat24>(K.data())*v;
            hybrid_directional_error=std::max(hybrid_directional_error,
                (numerical-hybrid_analytical).norm()/std::max(1.,hybrid_analytical.norm()));
            ssa_hybrid_fused(x,K);
            const Vec24 fused_analytical=Eigen::Map<const Mat24>(K.data())*v;
            fused_directional_error=std::max(fused_directional_error,
                (numerical-fused_analytical).norm()/std::max(1.,fused_analytical.norm()));
#endif
        }
        if (!(directional_error<1e-7)) throw std::runtime_error("directional tangent mismatch");
        std::cout<<"PASS directional tangent relative error="<<directional_error<<'\n';
#ifdef FEM_FULL_SOLID_SSA
        if (!(ssa_directional_error<1e-7)) throw std::runtime_error("SSA directional tangent mismatch");
        std::cout<<"PASS SSA directional tangent relative error="<<ssa_directional_error<<'\n';
        if (!(scheduled_directional_error<1e-7)) throw std::runtime_error("scheduled SSA directional tangent mismatch");
        std::cout<<"PASS scheduled SSA directional tangent relative error="<<scheduled_directional_error<<'\n';
        if (!(hybrid_directional_error<1e-7)) throw std::runtime_error("hybrid SSA directional tangent mismatch");
        std::cout<<"PASS hybrid SSA directional tangent relative error="<<hybrid_directional_error<<'\n';
        if (!(fused_directional_error<1e-7)) throw std::runtime_error("fused hybrid SSA directional tangent mismatch");
        std::cout<<"PASS fused hybrid SSA directional tangent relative error="<<fused_directional_error<<'\n';
#endif
        if (n==0) return 0; // validation only
        std::array<std::array<double,repeats>,paths.size()> times{};
        for (std::size_t r=0;r<repeats;++r) {
            std::array<double,paths.size()> sums{};
            for (std::size_t j=0;j<paths.size();++j) {
                const auto p=(j+r)%paths.size();
                const auto [t,sum]=measure(paths[p],c,n);
                times[p][r]=t;sums[p]=sum;
                std::cout<<"round="<<r+1<<' '<<names[p]<<" ns/element="<<std::fixed<<std::setprecision(2)<<t
                         <<" ns/ip="<<t/8<<" checksum="<<std::setprecision(12)<<sum<<'\n';
            }
            for (double sum:sums) if (!std::isfinite(sum) || std::abs(sum-sums[0])>1e-9*(1.+std::abs(sums[0])))
                throw std::runtime_error("checksum mismatch");
        }
        for (auto& t:times) std::sort(t.begin(),t.end());
        std::cout<<"MEDIAN (lower is better)\n";
        for (std::size_t p=0;p<paths.size();++p) {
            const double t=times[p][repeats/2];
            std::cout<<names[p]<<" ns/element="<<std::fixed<<std::setprecision(2)<<t
                     <<" ns/ip="<<t/8<<" relative_to_femaster="<<t/times[0][repeats/2]<<"x\n";
        }
    } catch (const std::exception& e) { std::cerr<<e.what()<<'\n';return 1; }
}
