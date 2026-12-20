#pragma once
#include "case.h"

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
Response evaluate_material(const Strain&,const solid_full::Material&,double beta);
void graph_stats();
// Requires a symmetric material tangent (e.g. Hessian of a potential).
// Adds the force and the full tangent of one integration point.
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
        add_symmetric(c,k,m,f,K);
    }
    return energy;
}
} // namespace solid_potential
