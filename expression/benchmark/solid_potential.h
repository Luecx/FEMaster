#pragma once
#include "../../src/benchmark/solid_full_unified.h"

namespace solid_potential {
using solid_full::Case;
using solid_full::Stiffness;
using Force=std::array<double,24>;
using Strain=std::array<double,6>;

struct Kinematics {
    Strain E;
    std::array<double,24> G;
    std::array<double,9> F;
    std::array<double,144> B;
    double omega;
};
struct Response {
    double energy;
    Strain stress;
    solid_full::Material tangent;
};
using MaterialLaw=Response(*)(const Strain&,const solid_full::Material&);

void kinematics(const Case&,const std::array<double,3>&,double,Kinematics&);
void add(const Case&,const Kinematics&,const Response&,Force&,Stiffness&);
Response evaluate_material(const Strain&,const solid_full::Material&,double beta);
void graph_stats();
// Requires a symmetric material tangent (e.g. Hessian of a potential).
// Only one physical triangle of K is updated; mirror after integration.
void add_symmetric(const Case&,const Kinematics&,const Response&,Force&,Stiffness&);

inline double element(const Case& c,MaterialLaw material,Force& f,Stiffness& K) {
    f.fill(0.);
    K.fill(0.);
    double energy=0.;
    for (const auto& xi:solid_full::points) {
        Kinematics k;
        kinematics(c,xi,1.,k);
        const auto m=material(k.E,c.C);
        energy+=k.omega*m.energy;
        add(c,k,m,f,K);
    }
    return energy;
}
inline double element_symmetric(const Case& c,MaterialLaw material,Force& f,Stiffness& K) {
    f.fill(0.);
    K.fill(0.);
    double energy=0.;
    for (const auto& xi:solid_full::points) {
        Kinematics k;
        kinematics(c,xi,1.,k);
        const auto m=material(k.E,c.C);
        energy+=k.omega*m.energy;
        add_symmetric(c,k,m,f,K);
    }
    // The generator writes the upper triangle of the row-major output
    // array (lower triangle in FEMaster's column-major representation).
    for (std::size_t i=0;i<24;++i)
        for (std::size_t j=0;j<i;++j) K[i*24+j]=K[j*24+i];
    return energy;
}
} // namespace solid_potential
