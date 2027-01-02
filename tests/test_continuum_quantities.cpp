#include "../src/continuum/kinematics/quantities/continuum_strain.h"
#include "../src/continuum/kinematics/quantities/generalized_strain.h"
#include "../src/continuum/kinematics/quantities/norm.h"
#include "../src/continuum/kinematics/quantities/shell_strain.h"
#include "../src/continuum/kinematics/quantities/drilling_strain.h"

#include <cmath>
#include <stdexcept>
#include <type_traits>
#ifndef FEM_QUANTITY_STANDALONE_TEST
#include <gtest/gtest.h>
#endif

using namespace fem;
using namespace fem::kinematics;

namespace {
void require(bool valid, const char* message) {
    if (!valid) throw std::runtime_error(message);
}

constexpr Precision h = sizeof(Precision)==8 ? Precision(1e-5) : Precision(2e-3);
constexpr Precision tol = sizeof(Precision)==8 ? Precision(2e-8) : Precision(2e-3);

// Compare the same physical map at all orders, then check its first and second
// directional derivatives, using order 0 and order 1 as independent evaluations.
template<class Evaluate, class Coordinates, int N>
void check_map(Evaluate evaluate, Coordinates coordinates, const StaticVector<N>& q) {
    StaticVector<N> direction;
    for (Index i=0;i<N;++i) direction(i)=std::sin(Precision(0.7)*(i+1));
    direction.normalize();
    const StaticVector<N> plus=q+h*direction, minus=q-h*direction;
    const auto a=evaluate(q,std::integral_constant<int,2>{});
    const auto b=evaluate(q,std::integral_constant<int,1>{});
    const auto c=evaluate(q,std::integral_constant<int,0>{});
    require(coordinates(a.value).isApprox(coordinates(b.value),tol),"value order 1");
    require(coordinates(a.value).isApprox(coordinates(c.value),tol),"value order 0");
    require(a.jacobian.isApprox(b.jacobian,tol),"jacobian order 1");
    const auto p0=evaluate(plus,std::integral_constant<int,0>{});
    const auto m0=evaluate(minus,std::integral_constant<int,0>{});
    const auto p1=evaluate(plus,std::integral_constant<int,1>{});
    const auto m1=evaluate(minus,std::integral_constant<int,1>{});
    const auto fd=((coordinates(p0.value)-coordinates(m0.value))/(2*h)).eval();
    require((fd-a.jacobian*direction).norm()<tol*(1+fd.norm()),"directional jacobian");
    const auto fdB=((p1.jacobian-m1.jacobian)/(2*h)).eval();
    for (Index i=0;i<a.components;++i) {
        require(a.hessian[i].isApprox(a.hessian[i].transpose(),tol),"symmetric Hessian");
        require((fdB.row(i).transpose()-a.hessian[i]*direction).norm()<tol*(1+fdB.row(i).norm()),
                "directional Hessian");
    }
}

void scalar_and_rotation() {
    static_assert(std::is_empty_v<decltype(Quantity<8,24,0>::jacobian)>);
    static_assert(std::is_empty_v<decltype(Quantity<8,24,1>::hessian)>);
    const auto as_vector=[](const auto& v){return v;};
    const Vec3 q(0.3,-0.4,0.2);
    check_map([](const Vec3& x,auto order){return Norm<3,decltype(order)::value>(x);},as_vector,q);
    check_map([](const Vec3& x,auto order){
        return NodalRotation<decltype(order)::value>(x).rotate(Vec3(0.4,0.3,1.0));
    },as_vector,q);
}

void solid_maps() {
    const auto voigt=[](const auto& v){return v.voigt();};
    const auto metric=[](const auto& v){return Strain(v.tensor()).voigt();};
    StaticMatrix<4,3> d;
    d << -1,-1,-1, 1,0,0, 0,1,0, 0,0,1;
    StaticVector<12> q;
    for (Index i=0;i<12;++i) q(i)=Precision(0.08)*std::sin(Precision(i));
    check_map([&](const auto& x,auto order){
        return DeformationGradientQuantity<12,decltype(order)::value>(x,d).right_cauchy_green();
    },metric,q);
    check_map([&](const auto& x,auto order){
        return DeformationGradientQuantity<12,decltype(order)::value>(x,d).left_cauchy_green();
    },metric,q);
    check_map([&](const auto& x,auto order){
        return DeformationGradientQuantity<12,decltype(order)::value>(x,d).green_lagrange();
    },voigt,q);
    // Non-affine F exercises the second chain rule term J_outer * H_inner.
    check_map([](const Vec3& x,auto order) {
        constexpr int O=decltype(order)::value;
        Mat3 F=Mat3::Identity();
        F(0,0)+=x(0)*x(0); F(1,2)=std::sin(x(1)); F(2,0)=x(0)*x(2);
        DeformationGradientQuantity<3,O> f{DeformationGradient(F)};
        if constexpr (O>=1) {
            f.jacobian(0,0)=2*x(0);
            f.jacobian(7,1)=std::cos(x(1));
            f.jacobian(2,0)=x(2); f.jacobian(2,2)=x(0);
        }
        if constexpr (O>=2) {
            f.hessian[0](0,0)=2;
            f.hessian[7](1,1)=-std::sin(x(1));
            f.hessian[2](0,2)=f.hessian[2](2,0)=1;
        }
        return f.green_lagrange();
    },voigt,Vec3(0.2,0.3,-0.4));
    const auto F=DeformationGradientQuantity<12,2>(q,d);
    const auto direct=F.green_lagrange(), chained=F.right_cauchy_green().green_lagrange();
    require(direct.value.voigt().isApprox(chained.value.voigt(),tol),"direct/chained strain");
    require(direct.jacobian.isApprox(chained.jacobian,tol),"direct/chained jacobian");
    for (Index i=0;i<6;++i) require(direct.hessian[i].isApprox(chained.hessian[i],tol),"direct/chained Hessian");
    require(direct.right_cauchy_green().jacobian.isApprox(F.right_cauchy_green().jacobian,tol),"inverse metric");
    const auto H=DeformationGradientQuantity<>(F.value).hencky();
    require(H.value.right_cauchy_green().tensor().isApprox(F.value.right_cauchy_green().tensor(),tol),"Hencky value");
}

void shell_maps() {
    StaticMatrix<3,4> X;
    X << 0,1,1,0, 0,0,1,1, 0,0.05,0.1,0;
    StaticMatrix<3,4> D=StaticMatrix<3,4>::Zero(); D.row(2).setOnes();
    const Vec4 n=Vec4::Constant(0.25), nr(-0.25,0.25,0.25,-0.25), ns(-0.25,-0.25,0.25,0.25);
    const auto ref=compatible_shell_reference<4>(n,nr,ns,X,D);
    StaticVector<24> q;
    for (Index i=0;i<24;++i) q(i)=Precision(0.13)*std::sin(Precision(i+1));
    auto evaluate=[&](const StaticVector<24>& x,auto order,auto drill) {
        constexpr int O=decltype(order)::value;
        const std::array<NodalRotation<O>,4> rotations{
            NodalRotation<O>(x.template segment<3>(3)), NodalRotation<O>(x.template segment<3>(9)),
            NodalRotation<O>(x.template segment<3>(15)), NodalRotation<O>(x.template segment<3>(21))};
        StaticMatrix<3,4> positions=X;
        for (Index a=0;a<4;++a) positions.col(a)+=x.template segment<3>(6*a);
        if constexpr (decltype(drill)::value) {
            return DrillingStrain<4,O>(positions,rotations,n,nr,ns,Mat3::Identity());
        } else {
            const ShellNodalKinematics<4,O> nodes(positions,D,rotations);
            return ShellStrain<4,8,O>(nodes,ref);
        }
    };
    const auto as_vector=[](const auto& v){return v;};
    check_map([&](const auto& x,auto o){return evaluate(x,o,std::false_type{});},as_vector,q);
    check_map([&](const auto& x,auto o){return evaluate(x,o,std::true_type{});},as_vector,q);
    check_map([&](const auto& x,auto order) {
        constexpr int O=decltype(order)::value;
        auto raw=evaluate(x,order,std::false_type{});
        Quantity<8,24,O> natural;
        natural.set_zero();
        natural.add_transformed(Mat8::Identity(),raw);
        return ShellGeneralizedStrainQuantity<24,O>(natural,Mat8::Identity());
    },[](const auto& v){return v.values();},q);
    check_map([](const StaticVector<8>& x,auto order){
        constexpr int O=decltype(order)::value;
        ShellGeneralizedStrainQuantity<8,O> s{ShellGeneralizedStrain(x)};
        if constexpr (O>=1) s.jacobian.setIdentity();
        Mat2 R; R << 0,-1,1,0;
        return s.transformed(R).at_thickness(Precision(0.15));
    },[](const auto& v){return v.voigt();},StaticVector<8>(q.head<8>()));
}
}

#ifdef FEM_QUANTITY_STANDALONE_TEST
#include <iostream>
int main() {
    try {scalar_and_rotation(); solid_maps(); shell_maps();}
    catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
    std::cout<<"Quantity value/first/second derivative tests passed\n";
}
#else
TEST(ContinuumQuantities, ScalarAndRotation) {EXPECT_NO_THROW(scalar_and_rotation());}
TEST(ContinuumQuantities, SolidMaps) {EXPECT_NO_THROW(solid_maps());}
TEST(ContinuumQuantities, ShellMaps) {EXPECT_NO_THROW(shell_maps());}
#endif
