/**
 * @file test_elements.cpp
 * @brief Tests shell, membrane and truss elements through compiled model data.
 */

#include "../src/cos/rectangular_system.h"
#include "../src/material/isotropic_elasticity.h"
#include "../src/model/model.h"
#include "../src/model/shell/qspt.h"
#include "../src/model/solid/c3d5.h"
#include "../src/model/shell/frt_shell_s4.h"
#include "../src/model/truss/truss.h"
#include "../src/section/section_shell_abd.h"
#include "../src/section/section_shell_integrated.h"
#include "../src/section/section_truss.h"

#include <gtest/gtest.h>

namespace {

fem::model::Model build_qspt_model(bool with_density) {
    fem::model::Model model;

    model.set_node(0, 0.0, 0.0, 0.0);
    model.set_node(1, 1.0, 0.0, 0.0);
    model.set_node(2, 1.0, 1.0, 0.0);
    model.set_node(3, 0.0, 1.0, 0.0);
    model.set_element<fem::model::QSPT>(0, 0, 1, 2, 3);

    auto material = std::make_shared<fem::material::Material>("MAT");
    material->set_elasticity<fem::material::IsotropicElasticity>(100.0, 0.0);
    if (with_density) material->set_density(10.0);
    model.add_material(material);

    const auto part = model._data->parts.get();
    model.add_section(std::make_shared<fem::IntegratedShellSection>(
        material,
        part->elem_sets.get(SET_ELEM_ALL),
        0.1,
        nullptr
    ));
    model.compile();

    return model;
}

} // namespace

TEST(Elements_C3D5, CollapsedHexConnectivityPreservesPyramidType) {
    fem::model::Model model;

    model.set_node(10, 0.0, 0.0, 0.0);
    model.set_node(11, 1.0, 0.0, 0.0);
    model.set_node(12, 1.0, 1.0, 0.0);
    model.set_node(13, 0.0, 1.0, 0.0);
    model.set_node(14, 0.5, 0.5, 1.0);
    model.set_element<fem::model::C3D5>(77, 10, 11, 12, 13, 14);

    // Part topology and polymorphic copies retain the concrete C3D5 type.
    auto source = model._data->parts.get()->elements.at(77);
    ASSERT_NE(source->as<fem::model::C3D5>(), nullptr);
    auto copy = source->copy();
    ASSERT_NE(copy->as<fem::model::C3D5>(), nullptr);
    EXPECT_EQ(copy->type_name(), "C3D5");

    model.compile();

    auto* pyramid = model._data->elements.at(model.compiled_element_id(77))->as<fem::model::C3D5>();
    ASSERT_NE(pyramid, nullptr);
    EXPECT_EQ(pyramid->type_name(), "C3D5");
    EXPECT_EQ(pyramid->n_nodes(), 8);

    // Four distinct base references; all upper hexahedral corners share the apex.
    for (fem::Index i = 0; i < 4; ++i) {
        EXPECT_EQ(pyramid->node_ids[i], model.compiled_node_id(10 + i));
    }
    for (fem::Index i = 4; i < 8; ++i) {
        EXPECT_EQ(pyramid->node_ids[i], model.compiled_node_id(14));
    }

    // The degenerate C3D8 quadrature integrates a unit-base, unit-height pyramid.
    EXPECT_NEAR(pyramid->volume(), 1.0 / 3.0, 1e-12);
}

TEST(Elements_QSPT, StiffnessMassAndShearFlowForUnitSquare) {
    auto model = build_qspt_model(true);
    auto* elem = model._data->elements[0]->as<fem::model::QSPT>();
    ASSERT_NE(elem, nullptr);

    // Reference state with zero displacement
    fem::model::State state;
    state.displacement = fem::model::Field("U0", fem::model::FieldDomain::NODE, 4, 6);
    model.step_begin(state);

    fem::Precision k_storage[12 * 12] {};
    fem::DynamicMatrix K = elem->evaluate(state, state, state, k_storage, nullptr, nullptr);
    EXPECT_TRUE(K.isApprox(K.transpose(), 1e-12));

    fem::StaticVector<12> u = fem::StaticVector<12>::Zero();
    u(6) = 1.0;
    u(9) = 1.0;
    const fem::Precision energy = (u.transpose() * K * u)(0, 0);
    EXPECT_NEAR(energy, 5.0, 1e-12);

    fem::Precision m_storage[12 * 12] {};
    fem::DynamicMatrix M = elem->mass(m_storage);
    EXPECT_TRUE(M.isApprox(M.transpose(), 1e-12));
    EXPECT_NEAR(M.sum(), 3.0, 1e-12);

    fem::model::Field displacement{"U", fem::model::FieldDomain::NODE, 4, 6};
    displacement.set_zero();
    displacement(2, 0) = 1.0;
    displacement(3, 0) = 1.0;

    auto shear_flow = model.compute_shear_flow(state, displacement);
    ASSERT_EQ(shear_flow.rows(), 4);
    ASSERT_EQ(shear_flow.components(), 1);

    const fem::Precision expected[4] {-5.0, 5.0, -5.0, 5.0};
    for (fem::Index i = 0; i < 4; ++i) {
        EXPECT_NEAR(shear_flow(i, 0), expected[i], 1e-12);
    }

    auto compliance = model.compute_compliance(state, displacement);
    EXPECT_NEAR(compliance(0, 0), 5.0, 1e-12);
}

TEST(Elements_QSPT, MassMatrixIsZeroWithoutDensity) {
    auto model = build_qspt_model(false);
    auto* elem = model._data->elements[0]->as<fem::model::QSPT>();
    ASSERT_NE(elem, nullptr);

    fem::Precision storage[12 * 12] {};
    fem::DynamicMatrix M = elem->mass(storage);
    EXPECT_NEAR(M.norm(), 0.0, 1e-12);
}

TEST(Elements_S4, ABDMaterialUsesMaterialDensityForMass) {
    fem::model::Model model;

    model.set_node(0, 0.0, 0.0, 0.0);
    model.set_node(1, 1.0, 0.0, 0.0);
    model.set_node(2, 1.0, 1.0, 0.0);
    model.set_node(3, 0.0, 1.0, 0.0);
    model.set_element<fem::model::FRTShellS4>(0, 0, 1, 2, 3);

    auto material = std::make_shared<fem::material::Material>("MAT");
    material->set_density(10.0);
    model.add_material(material);

    fem::StaticMatrix<6, 6> abd   = fem::StaticMatrix<6, 6>::Identity();
    fem::StaticMatrix<2, 2> shear = fem::StaticMatrix<2, 2>::Identity();
    model.add_section(std::make_shared<fem::ABDShellSection>(
        material,
        model._data->parts.get()->elem_sets.get(SET_ELEM_ALL),
        0.1,
        abd,
        shear,
        nullptr
    ));
    model.compile();

    // Prepare the reference geometry required by shell evaluation
    fem::model::State state;
    state.displacement = fem::model::Field("U0", fem::model::FieldDomain::NODE, 4, 6);
    model.step_begin(state);

    auto* elem = model._data->elements[0]->as<fem::model::FRTShellS4>();
    ASSERT_NE(elem, nullptr);

    fem::Precision k_storage[24 * 24] {};
    fem::DynamicMatrix K = elem->evaluate(state, state, state, k_storage, nullptr, nullptr);
    EXPECT_TRUE(K.isApprox(K.transpose(), 1e-12));

    fem::Precision m_storage[24 * 24] {};
    fem::DynamicMatrix M = elem->mass(m_storage);
    EXPECT_TRUE(M.isApprox(M.transpose(), 1e-12));

    fem::Precision ux_mass = 0.0;
    for (fem::Index i = 0; i < 4; ++i) {
        for (fem::Index j = 0; j < 4; ++j) {
            ux_mass += M(6 * i, 6 * j);
        }
    }
    EXPECT_NEAR(ux_mass, 1.0, 1e-12);
}

TEST(Elements_S4, ShellResultantsUseThirdOrientationAxisAsMaterialOne) {
    fem::model::Model model;

    model.set_node(0, 0.0, 0.0, 0.0);
    model.set_node(1, 1.0, 0.0, 0.0);
    model.set_node(2, 1.0, 1.0, 0.0);
    model.set_node(3, 0.0, 1.0, 0.0);
    model.set_element<fem::model::FRTShellS4>(0, 0, 1, 2, 3);

    auto orientation = std::make_shared<fem::cos::RectangularSystem>(
        "ORI",
        fem::Vec3(1.0, 0.0, 0.0),
        fem::Vec3(0.0, 0.0, -1.0)
    );
    model.add_coordinate_system(orientation);

    auto material = std::make_shared<fem::material::Material>("MAT");
    model.add_material(material);

    fem::StaticMatrix<6, 6> abd   = fem::StaticMatrix<6, 6>::Identity();
    fem::StaticMatrix<2, 2> shear = fem::StaticMatrix<2, 2>::Identity();
    model.add_section(std::make_shared<fem::ABDShellSection>(
        material,
        model._data->parts.get()->elem_sets.get(SET_ELEM_ALL),
        1.0,
        abd,
        shear,
        orientation,
        2
    ));
    model.compile();

    // Prepare the reference geometry required by shell evaluation
    fem::model::State state;
    state.displacement = fem::model::Field("U0", fem::model::FieldDomain::NODE, 4, 6);
    model.step_begin(state);

    fem::model::Field displacement{"U", fem::model::FieldDomain::NODE, 4, 6};
    displacement.set_zero();
    displacement(1, 0) = 1.0;
    displacement(2, 0) = 1.0;

    fem::model::State target;
    target.displacement = displacement;

    auto [forces, moments] = model.compute_section_forces(state, state, target);
    for (fem::Index node = 0; node < 4; ++node) {
        EXPECT_NEAR(forces(node, 0), 0.0, 1e-12);
        EXPECT_NEAR(forces(node, 1), 1.0, 1e-12);
        for (fem::Index col = 2; col < 6; ++col) {
            EXPECT_NEAR(forces(node, col), 0.0, 1e-12);
        }
        for (fem::Index col = 0; col < 3; ++col) {
            EXPECT_NEAR(moments(node, col), 0.0, 1e-12);
        }
    }
}

TEST(Elements_S4, TransverseShearResultantsFollowShellXThenY) {
    fem::model::Model model;

    model.set_node(0, 0.0, 0.0, 0.0);
    model.set_node(1, 1.0, 0.0, 0.0);
    model.set_node(2, 1.0, 1.0, 0.0);
    model.set_node(3, 0.0, 1.0, 0.0);
    model.set_element<fem::model::FRTShellS4>(0, 0, 1, 2, 3);

    auto material = std::make_shared<fem::material::Material>("MAT");
    model.add_material(material);

    fem::StaticMatrix<6, 6> abd   = fem::StaticMatrix<6, 6>::Identity();
    fem::StaticMatrix<2, 2> shear = fem::StaticMatrix<2, 2>::Zero();
    shear(0, 0) = 2.0;
    shear(1, 1) = 3.0;

    model.add_section(std::make_shared<fem::ABDShellSection>(
        material,
        model._data->parts.get()->elem_sets.get(SET_ELEM_ALL),
        1.0,
        abd,
        shear,
        nullptr
    ));
    model.compile();

    // Prepare the reference geometry required by shell evaluation
    fem::model::State state;
    state.displacement = fem::model::Field("U0", fem::model::FieldDomain::NODE, 4, 6);
    model.step_begin(state);

    fem::model::Field displacement{"U", fem::model::FieldDomain::NODE, 4, 6};
    displacement.set_zero();
    displacement(2, 2) = 1.0;
    displacement(3, 2) = 1.0;

    fem::model::State target;
    target.displacement = displacement;

    auto [forces, moments] = model.compute_section_forces(state, state, target);
    for (fem::Index node = 0; node < 4; ++node) {
        EXPECT_NEAR(forces(node, 3), 0.0, 1e-12);
        EXPECT_NEAR(forces(node, 4), 3.0, 1e-12);
        EXPECT_NEAR(forces(node, 5), 0.0, 1e-12);
    }
}

TEST(Elements_Truss, UsesDedicatedTrussSectionArea) {
    fem::model::Model model;

    model.set_node(0, 0.0, 0.0, 0.0);
    model.set_node(1, 1.0, 0.0, 0.0);
    model.set_element<fem::model::T3>(0, 0, 1);

    auto material = std::make_shared<fem::material::Material>("MAT");
    material->set_elasticity<fem::material::IsotropicElasticity>(6.0, 0.0);
    material->set_density(3.0);
    model.add_material(material);

    model.add_section(std::make_shared<fem::TrussSection>(
        material,
        model._data->parts.get()->elem_sets.get(SET_ELEM_ALL),
        2.0
    ));
    model.compile();

    auto* elem = model._data->elements[0]->as<fem::model::T3>();
    ASSERT_NE(elem, nullptr);
    ASSERT_NE(elem->get_section(), nullptr);
    EXPECT_NEAR(elem->get_section()->area_, 2.0, 1e-12);

    // Reference state with zero displacement
    fem::model::State state;
    state.displacement = fem::model::Field("U0", fem::model::FieldDomain::NODE, 2, 6);
    model.step_begin(state);

    fem::Precision k_storage[6 * 6] {};
    fem::DynamicMatrix K = elem->evaluate(state, state, state, k_storage, nullptr, nullptr);
    EXPECT_NEAR(K(0, 0), 12.0, 1e-12);
    EXPECT_NEAR(K(0, 3), -12.0, 1e-12);
    EXPECT_NEAR(K(3, 0), -12.0, 1e-12);
    EXPECT_NEAR(K(3, 3), 12.0, 1e-12);

    fem::Precision m_storage[6 * 6] {};
    fem::DynamicMatrix M = elem->mass(m_storage);
    EXPECT_NEAR(M(0, 0), 3.0, 1e-12);
    EXPECT_NEAR(M(3, 3), 3.0, 1e-12);

    fem::model::Field displacement{"U", fem::model::FieldDomain::NODE, 2, 6};
    displacement.set_zero();
    displacement(1, 0) = 1.0;

    fem::model::State target;
    target.displacement = displacement;

    const auto [section_forces, section_moments] = model.compute_section_forces(state, state, target);
    ASSERT_EQ(section_forces.rows(), 2);
    ASSERT_EQ(section_forces.components(), 6);
    ASSERT_EQ(section_moments.rows(), 2);
    ASSERT_EQ(section_moments.components(), 3);
    EXPECT_NEAR(section_forces(0, 0), 12.0, 1e-12);
    EXPECT_NEAR(section_forces(1, 0), 12.0, 1e-12);
    for (fem::Index col = 1; col < 6; ++col) {
        EXPECT_NEAR(section_forces(0, col), 0.0, 1e-12);
        EXPECT_NEAR(section_forces(1, col), 0.0, 1e-12);
    }
    for (fem::Index col = 0; col < 3; ++col) {
        EXPECT_NEAR(section_moments(0, col), 0.0, 1e-12);
        EXPECT_NEAR(section_moments(1, col), 0.0, 1e-12);
    }
}
