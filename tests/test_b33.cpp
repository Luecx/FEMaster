/**
 * @file test_b33.cpp
 * @brief Tests the geometrically exact two-node B33 beam.
 */

#include "../src/material/isotropic_elasticity.h"
#include "../src/math/so3.h"
#include "../src/model/beam/b33.h"
#include "../src/model/model.h"
#include "../src/section/profile.h"
#include "../src/section/section_beam.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <memory>

using namespace fem;

namespace {

model::Model build_b33_model(bool with_offsets = true) {
    model::Model model;

    model.set_node(0, 0.0, 0.0, 0.0);
    model.set_node(1, 2.0, 0.0, 0.0);
    model.set_element<model::B33>(0, 0, 1);

    auto material = std::make_shared<material::Material>("MAT");
    material->set_elasticity<material::IsotropicElasticity>(1000.0, 0.25);
    material->set_density(3.0);
    model.add_material(material);

    auto profile = std::make_shared<Profile>(
        "P",
        2.0,
        0.30,
        0.40,
        0.10,
        0.02,
        with_offsets ? 0.12 : 0.0,
        with_offsets ? -0.08 : 0.0,
        with_offsets ? -0.05 : 0.0,
        with_offsets ? 0.06 : 0.0,
        1.50,
        1.40
    );
    model.add_profile(profile);

    auto section = std::make_shared<BeamSection>();
    section->material_  = material;
    section->profile_   = profile;
    section->direction_ = Vec3(0.0, 1.0, 0.0);
    section->region_    = model._data->parts.get()->elem_sets.get(SET_ELEM_ALL);
    model.add_section(section);

    model.compile();
    return model;
}

model::NodeData exact_force(model::B33& element, const model::Field& displacement) {
    model::NodeData force("F", model::FieldDomain::ELEMENT_NODAL, 2, 6);
    force.set_zero();
    element.evaluate(
        nullptr,
        nullptr,
        &force,
        &displacement,
        nullptr,
        &displacement,
        nullptr,
        false
    );
    return force;
}

StaticVector<12> gather_force(const model::NodeData& force) {
    StaticVector<12> result = StaticVector<12>::Zero();
    for (Index node = 0; node < 2; ++node) {
        for (Index dof = 0; dof < 6; ++dof) {
            result(6 * node + dof) = force(node, dof);
        }
    }
    return result;
}

} // namespace

TEST(Elements_B33, ReferenceTangentAndMassAreSymmetric) {
    auto model = build_b33_model();
    auto* element = model._data->elements[0]->as<model::B33>();
    ASSERT_NE(element, nullptr);

    Precision stiffness_storage[12 * 12] {};
    DynamicMatrix K = element->evaluate(
        stiffness_storage,
        nullptr,
        nullptr,
        nullptr,
        nullptr,
        nullptr,
        nullptr,
        false
    );

    Precision mass_storage[12 * 12] {};
    DynamicMatrix M = element->mass(mass_storage);

    EXPECT_TRUE(K.allFinite());
    EXPECT_TRUE(M.allFinite());
    EXPECT_TRUE(K.isApprox(K.transpose(), 1e-10));
    EXPECT_TRUE(M.isApprox(M.transpose(), 1e-12));
    EXPECT_GT(K.norm(), Precision(0));
    EXPECT_GT(M.norm(), Precision(0));
}

TEST(Elements_B33, FiniteRigidBodyMotionIsExactlyStrainFreeWithOffsets) {
    auto model = build_b33_model(true);
    auto* element = model._data->elements[0]->as<model::B33>();
    ASSERT_NE(element, nullptr);

    const Vec3 theta(0.45, -0.25, 0.30);
    const Mat3 R = math::so3::rotation_matrix(theta);
    const Vec3 translation(0.35, -0.20, 0.15);

    model::Field displacement("U", model::FieldDomain::NODE, 2, 6);
    displacement.set_zero();

    const std::array<Vec3, 2> X{
        Vec3(0.0, 0.0, 0.0),
        Vec3(2.0, 0.0, 0.0)
    };

    for (Index node = 0; node < 2; ++node) {
        const Vec3 u = translation + R * X[node] - X[node];
        for (Index d = 0; d < 3; ++d) {
            displacement(node, d)     = u(d);
            displacement(node, d + 3) = theta(d);
        }
    }

    const auto force = exact_force(*element, displacement);
    EXPECT_LT(gather_force(force).norm(), Precision(1e-8));
}

TEST(Elements_B33, NonlinearTangentMatchesExactResidualDerivative) {
    auto model = build_b33_model(true);
    auto* element = model._data->elements[0]->as<model::B33>();
    ASSERT_NE(element, nullptr);

    model::Field state("U", model::FieldDomain::NODE, 2, 6);
    state.set_zero();
    state(0, 1) = -0.03;
    state(0, 3) =  0.08;
    state(1, 0) =  0.06;
    state(1, 1) =  0.15;
    state(1, 2) = -0.04;
    state(1, 3) =  0.12;
    state(1, 4) = -0.18;
    state(1, 5) =  0.22;

    Precision storage[12 * 12] {};
    DynamicMatrix K = element->evaluate(
        storage,
        nullptr,
        nullptr,
        &state,
        nullptr,
        &state,
        nullptr,
        false
    );

    const Precision h_translation = Precision(2e-6);
    const Precision h_rotation    = Precision(2e-6);

    for (Index column = 0; column < 12; ++column) {
        model::Field plus = state;
        model::Field minus = state;

        const Precision h = (column % 6) < 3
            ? h_translation
            : h_rotation;

        plus(column / 6, column % 6)  += h;
        minus(column / 6, column % 6) -= h;

        const StaticVector<12> f_plus =
            gather_force(exact_force(*element, plus));
        const StaticVector<12> f_minus =
            gather_force(exact_force(*element, minus));
        const StaticVector<12> numerical =
            (f_plus - f_minus) / (Precision(2) * h);

        const Precision scale =
            std::max(Precision(1), numerical.norm());
        EXPECT_LT(
            (K.col(column) - numerical).norm() / scale,
            Precision(2e-4)
        ) << "column " << column;
    }
}


TEST(Elements_B33, ReferenceTangentMatchesClassicalB33WithOffsets) {
    for (bool offsets : {false,true}) {
        auto model=build_b33_model(offsets);
        auto* e=model._data->elements[0]->as<model::B33>();
        Precision storage[144]{};
        const DynamicMatrix K=e->evaluate(storage,nullptr,nullptr,nullptr,nullptr,nullptr,nullptr,false);
        const DynamicMatrix reference=e->stiffness_impl();
        EXPECT_LT((K-reference).norm()/reference.norm(),Precision(1e-10));
    }
}

TEST(Elements_B33, AxialPrestressRecoversClassicalBeamColumnMatrix) {
    auto model=build_b33_model(false);
    auto* e=model._data->elements[0]->as<model::B33>();
    model::Field u("U",model::FieldDomain::NODE,2,6);
    u.set_zero();
    u(1,0)=0.02;
    Precision storage[144]{};
    const DynamicMatrix G=e->evaluate(nullptr,storage,nullptr,&u,nullptr,nullptr,nullptr,false);
    const Precision L=2, N=1000*2*0.02/L;
    StaticMatrix<4,4> expected;
    expected << 36,3*L,-36,3*L,
                3*L,4*L*L,-3*L,-L*L,
                -36,-3*L,36,-3*L,
                3*L,-L*L,-3*L,4*L*L;
    expected*=N/(30*L);
    const std::array<Index,4> map{1,5,7,11};
    for (Index i=0;i<4;++i)
        for (Index j=0;j<4;++j)
            EXPECT_NEAR(G(map[i],map[j]),expected(i,j),1e-9);
}

TEST(Elements_B33, AffinePerturbationUsesBaseTangent) {
    auto model=build_b33_model();
    auto* e=model._data->elements[0]->as<model::B33>();
    model::Field base("U0",model::FieldDomain::NODE,2,6);
    base.set_zero();
    base(1,1)=0.3;
    base(1,5)=0.2;
    model::Field target=base;
    target(1,2)+=0.01;
    target(0,4)+=0.02;
    model::NodeData f("F",model::FieldDomain::ELEMENT_NODAL,2,6);
    f.set_zero();
    Precision storage[144]{};
    const DynamicMatrix K=e->evaluate(storage,nullptr,&f,&target,nullptr,&base,nullptr,false);
    StaticVector<12> delta=StaticVector<12>::Zero();
    delta(8)=0.01;
    delta(4)=0.02;
    const auto expected=(gather_force(exact_force(*e,base))+K*delta).eval();
    EXPECT_LT((gather_force(f)-expected).norm(),Precision(1e-8));
}
