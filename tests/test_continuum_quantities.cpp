#include "../src/continuum/kinematics/deformation_gradient.h"
#include "../src/continuum/generalized/shell_generalized_strain.h"
#include "../src/continuum/generalized/beam_generalized_strain.h"
#include "../src/continuum/stress/stress_pk2.h"
#include "../src/continuum/stress/stress_kirchhoff.h"
#include "../src/continuum/stress/stress_mandel.h"
#include "../src/continuum/generalized/beam_stress_resultants.h"
#include "../src/continuum/generalized/shell_stress_resultants.h"
#include "../src/continuum/kinematics/quantities/norm.h"
#include "../src/continuum/kinematics/quantities/nodal_rotation.h"

#include <cmath>
#include <stdexcept>
#include <type_traits>
#ifndef FEM_QUANTITY_STANDALONE_TEST
#include <gtest/gtest.h>
#endif


namespace fem::continuum {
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
    require(coordinates(a).isApprox(coordinates(b),tol),"value order 1");
    require(coordinates(a).isApprox(coordinates(c),tol),"value order 0");
    require(a.gradient.isApprox(b.gradient,tol),"gradient order 1");
    const auto p0=evaluate(plus,std::integral_constant<int,0>{});
    const auto m0=evaluate(minus,std::integral_constant<int,0>{});
    const auto p1=evaluate(plus,std::integral_constant<int,1>{});
    const auto m1=evaluate(minus,std::integral_constant<int,1>{});
    const auto fd=((coordinates(p0)-coordinates(m0))/(2*h)).eval();
    require((fd-a.gradient*direction).norm()<tol*(1+fd.norm()),"directional gradient");
    const auto fdB=((p1.gradient-m1.gradient)/(2*h)).eval();
    for (Index i=0;i<a.components;++i) {
        require(a.hessian[i].isApprox(a.hessian[i].transpose(),tol),"symmetric Hessian");
        require((fdB.row(i).transpose()-a.hessian[i]*direction).norm()<tol*(1+fdB.row(i).norm()),
                "directional Hessian");
    }
}

void existing_value_types() {
    static_assert(std::is_same_v<fem::GreenLagrangeStrain,GreenLagrangeStrain<0,0>>);
    static_assert(std::is_same_v<DeformationGradient<>,DeformationGradient<0,0>>);
    static_assert(std::is_same_v<ShellGeneralizedStrain<>,ShellGeneralizedStrain<0,0>>);
    static_assert(std::is_base_of_v<Quantity<6,24,2>,GreenLagrangeStrain<24,2>>);
    static_assert(std::is_base_of_v<Quantity<6>,PK2Stress>);
    static_assert(std::is_base_of_v<Quantity<8>,ShellStressResultants>);
    const DeformationGradient<> F;
    require(F.tensor().isIdentity(tol) && F.jacobian()==Precision(1),"undeformed F");
    require(F.green_lagrange().voigt().isZero(tol),"zero GL strain");
    const auto C=F.right_cauchy_green();
    require(C.tensor().isIdentity(tol) && C.stretch().tensor().isIdentity(tol),"undeformed C");
    GreenLagrangeStrain<> E;
    E.set(Strain<>::Component::GammaXY,Precision(0.2));
    require(std::abs(E.tensor()(0,1)-Precision(0.1))<tol,"strain shear convention");
    PK2Stress S;
    S.set(Stress::Component::XY,Precision(0.2));
    require(std::abs(S.tensor()(0,1)-Precision(0.2))<tol,"stress shear convention");
    require(S.to_cauchy(F).tensor().isApprox(S.tensor(),tol),"stress push forward at identity");
    require(BeamGeneralizedStrain<>().values().isZero(tol),"zero beam strain");
    require(ShellGeneralizedStrain<>().values().isZero(tol),"zero shell strain");
    require(BeamStressResultants().values().isZero(tol),"zero beam resultants");
    require(ShellStressResultants().values().isZero(tol),"zero shell resultants");
}

void tensor_storage() {
    static_assert(std::is_same_v<decltype(GreenLagrangeStrain<24,2>::value), Vec6>);
    static_assert(std::is_same_v<decltype(RightCauchyGreen<24,2>::value), Vec6>);
    static_assert(std::is_same_v<decltype(PK2Stress::value), Vec6>);
    static_assert(std::is_same_v<decltype(MandelStress::value), StaticVector<9>>);
    static_assert(std::is_same_v<decltype(DeformationGradient<>::value), StaticVector<9>>);
    static_assert(std::is_same_v<decltype(NodalRotation<>::value), StaticVector<9>>);
    static_assert(std::is_same_v<decltype(DeformationGradient<>().tensor()), Mat3>);

    Mat3 A;
    A << 1.2,0.2,0.3, -0.1,1.3,0.4, 0.1,-0.2,1.1;
    const Mat3 sym = Precision(0.5)*(A+A.transpose());
    Vec6 physical, engineering;
    physical << sym(0,0),sym(1,1),sym(2,2),sym(1,2),sym(0,2),sym(0,1);
    engineering = physical;
    engineering.tail<3>() *= Precision(2);
    const GreenLagrangeStrain<> E(A);
    const PK2Stress S(A);
    require(E.value.isApprox(engineering,tol) && E.tensor().isApprox(sym,tol),"strain vector/tensor");
    require(S.value.isApprox(physical,tol) && S.tensor().isApprox(sym,tol),"stress vector/tensor");
    require(std::abs(S.value.dot(E.value) - (S.tensor().array()*E.tensor().array()).sum())<tol,
            "work conjugacy");

    const DeformationGradient<> F(A);
    const RightCauchyGreen<> C(Mat3(A.transpose()*A));
    const LeftCauchyGreen<> b(Mat3(A*A.transpose()));
    require(F.tensor().isApprox(A,tol),"full F tensor");
    require(F.value.isApprox(Eigen::Map<const StaticVector<9>>(A.data()),tol),"column-major F");
    require(C.tensor().isApprox(A.transpose()*A,tol),"right metric tensor");
    require(b.tensor().isApprox(A*A.transpose(),tol),"left metric tensor");
    require(C.value.isApprox(Strain<>(C.tensor()).value,tol),"metric component order");
    require(b.value.isApprox(Strain<>(b.tensor()).value,tol),"left metric component order");
    require(C.green_lagrange().right_cauchy_green().value.isApprox(C.value,tol),"metric round trip");

    const MandelStress M(A);
    require(M.tensor().isApprox(A,tol),"non-symmetric Mandel tensor");
    require(M.value.isApprox(F.value,tol),"column-major Mandel");
    require(M.symmetric().tensor().isApprox(sym,tol),"symmetric Mandel");
    const auto tau = S.to_kirchhoff(F);
    require(tau.to_mandel(F).to_kirchhoff(F).tensor().isApprox(tau.tensor(),tol),"Mandel Kirchhoff round trip");
    require(S.to_mandel(C).to_pk2(C).tensor().isApprox(S.tensor(),tol),"Mandel PK2 round trip");

    Mat3 R;
    R << 0,-1,0, 1,0,0, 0,0,1;
    require(M.transformed(Mat3::Identity(),R).tensor().isApprox(R.transpose()*A*R,tol),"Mandel rotation");
    require(S.transformed(Mat3::Identity(),R).tensor().isApprox(R.transpose()*sym*R,tol),"stress rotation");
    require(E.transformed(Mat3::Identity(),R).tensor().isApprox(R.transpose()*sym*R,tol),"strain rotation");

    GreenLagrangeStrain<3,2> differentiated(A);
    differentiated.gradient.setOnes();
    for (auto& H : differentiated.hessian) H.setOnes();
    differentiated.set(Strain<3,2>::Component::GammaXY,Precision(0.5));
    require(differentiated.value(5)==Precision(0.5) &&
            differentiated.gradient.row(5).isZero() && differentiated.hessian[5].isZero(),
            "component write resets matching derivative row");
}

void scalar_and_rotation() {
    static_assert(std::is_empty_v<decltype(Quantity<8,24,0>::gradient)>);
    static_assert(std::is_empty_v<decltype(Quantity<8,24,1>::hessian)>);
    const auto as_vector=[](const auto& v){return v.value;};
    const Vec3 q(0.3,-0.4,0.2);
    check_map([](const Vec3& x,auto order){return Norm<3,decltype(order)::value>(x);},as_vector,q);
    check_map([](const Vec3& x,auto order){return NodalRotation<decltype(order)::value>(x);},as_vector,q);
    check_map([](const Vec3& x,auto order){
        return NodalRotation<decltype(order)::value>(x).rotate(Vec3(0.4,0.3,1.0));
    },as_vector,q);
}

void solid_maps() {
    const auto voigt=[](const auto& v){return v.value;};
    const auto metric=[](const auto& v){return v.value;};
    StaticMatrix<4,3> d;
    d << -1,-1,-1, 1,0,0, 0,1,0, 0,0,1;
    StaticVector<12> q;
    for (Index i=0;i<12;++i) q(i)=Precision(0.08)*std::sin(Precision(i));
    check_map([&](const auto& x,auto order){
        return DeformationGradient<12,decltype(order)::value>(x,d);
    },voigt,q);
    check_map([&](const auto& x,auto order){
        return DeformationGradient<12,decltype(order)::value>(x,d).right_cauchy_green();
    },metric,q);
    check_map([&](const auto& x,auto order){
        return DeformationGradient<12,decltype(order)::value>(x,d).left_cauchy_green();
    },metric,q);
    check_map([&](const auto& x,auto order){
        return DeformationGradient<12,decltype(order)::value>(x,d).green_lagrange();
    },voigt,q);
    // Non-affine F exercises the second chain rule term J_outer * H_inner.
    check_map([](const Vec3& x,auto order) {
        constexpr int O=decltype(order)::value;
        Mat3 F=Mat3::Identity();
        F(0,0)+=x(0)*x(0); F(1,2)=std::sin(x(1)); F(2,0)=x(0)*x(2);
        DeformationGradient<3,O> f{F};
        if constexpr (O>=1) {
            f.gradient(0,0)=2*x(0);
            f.gradient(7,1)=std::cos(x(1));
            f.gradient(2,0)=x(2); f.gradient(2,2)=x(0);
        }
        if constexpr (O>=2) {
            f.hessian[0](0,0)=2;
            f.hessian[7](1,1)=-std::sin(x(1));
            f.hessian[2](0,2)=f.hessian[2](2,0)=1;
        }
        return f.green_lagrange();
    },voigt,Vec3(0.2,0.3,-0.4));
    const auto F=DeformationGradient<12,2>(q,d);
    const auto direct=F.green_lagrange(), chained=F.right_cauchy_green().green_lagrange();
    require(direct.voigt().isApprox(chained.voigt(),tol),"direct/chained strain");
    require(direct.gradient.isApprox(chained.gradient,tol),"direct/chained gradient");
    for (Index i=0;i<6;++i) require(direct.hessian[i].isApprox(chained.hessian[i],tol),"direct/chained Hessian");
    require(direct.right_cauchy_green().gradient.isApprox(F.right_cauchy_green().gradient,tol),"inverse metric");
    const auto H=DeformationGradient<>(F.tensor()).hencky();
    require(H.right_cauchy_green().tensor().isApprox(F.right_cauchy_green().tensor(),tol),"Hencky value");
}

void generalized_strain_maps() {
    // Curved natural strain field of eight inputs with known derivatives
    StaticVector<8> q;
    for (Index i=0;i<8;++i) q(i)=Precision(0.13)*std::sin(Precision(i+1));
    check_map([](const StaticVector<8>& x,auto order) {
        constexpr int O=decltype(order)::value;
        Quantity<8,8,O> curved(StaticVector<8>(x.array().square()));
        if constexpr (O>=1) curved.gradient.diagonal()=Precision(2)*x;
        if constexpr (O>=2) for (Index i=0;i<8;++i) curved.hessian[i](i,i)=Precision(2);
        Quantity<8,8,O> natural;
        natural.set_zero();
        natural.add_transformed(Mat8::Identity(),curved);
        Mat2 R; R << 0,-1,1,0;
        return ShellGeneralizedStrain<8,O>(natural,Mat8::Identity()).transformed(R).at_thickness(Precision(0.15));
    },[](const auto& v){return v.voigt();},q);
}

void weighted_hessian() {
    // Contraction of all Hessians equals the explicit sum
    StaticMatrix<4,3> d;
    d << -1,-1,-1, 1,0,0, 0,1,0, 0,0,1;
    const StaticVector<12> q=StaticVector<12>::Constant(Precision(0.05));
    const auto E=DeformationGradient<12,2>(q,d).green_lagrange();
    Vec6 weights;
    weights << 1,-2,3,0.5,-0.25,2;
    StaticMatrix<12,12> sum=StaticMatrix<12,12>::Zero(), contracted=sum;
    for (Index i=0;i<6;++i) sum+=weights(i)*E.hessian[i];
    E.add_weighted_hessian(contracted,weights);
    require(contracted.isApprox(sum,tol),"weighted Hessian");
}
} // namespace
} // namespace fem::continuum

#ifdef FEM_QUANTITY_STANDALONE_TEST
#include <iostream>
int main() {
    try {fem::continuum::existing_value_types(); fem::continuum::tensor_storage(); fem::continuum::scalar_and_rotation(); fem::continuum::solid_maps(); fem::continuum::generalized_strain_maps(); fem::continuum::weighted_hessian();}
    catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
    std::cout<<"Quantity value/first/second derivative tests passed\n";
}
#else
TEST(ContinuumQuantities, ExistingValueTypes) {EXPECT_NO_THROW(fem::continuum::existing_value_types());}
TEST(ContinuumQuantities, TensorStorage) {EXPECT_NO_THROW(fem::continuum::tensor_storage());}
TEST(ContinuumQuantities, ScalarAndRotation) {EXPECT_NO_THROW(fem::continuum::scalar_and_rotation());}
TEST(ContinuumQuantities, SolidMaps) {EXPECT_NO_THROW(fem::continuum::solid_maps());}
TEST(ContinuumQuantities, GeneralizedStrainMaps) {EXPECT_NO_THROW(fem::continuum::generalized_strain_maps());}
TEST(ContinuumQuantities, WeightedHessian) {EXPECT_NO_THROW(fem::continuum::weighted_hessian());}
#endif
