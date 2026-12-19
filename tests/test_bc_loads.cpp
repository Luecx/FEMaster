/**
 * @file test_bc_loads.cpp
 * @brief Tests load accumulation, point masses and inertia relief on compiled models.
 */

#include "../src/bc/structural/load_c.h"
#include "../src/model/geometry/surface/surface8.h"
#include "../src/model/geometry/surface/surface6.h"
#include "../src/model/geometry/surface/surface4.h"
#include "../src/model/geometry/surface/surface3.h"
#include "../src/constraints/types/coupling.h"
#include "../src/bc/structural/load_p.h"
#include "../src/bc/structural/load_inertial.h"
#include "../src/bc/structural/load_v.h"
#include "../src/constraints/types/equation.h"
#include "../src/core/types_eig.h"
#include "../src/loadcase/tools/inertia_relief.h"
#include "../src/io/reader/parser.h"
#include "../src/bc/structural/support.h"
#include "../src/material/material.h"
#include "../src/model/model.h"
#include "../src/model/element/point.h"
#include "../src/section/section_point_mass.h"
#include "../src/model/solid/c3d8.h"
#include "../src/section/section_solid.h"

#include <gtest/gtest.h>
#include <array>
#include <memory>

using namespace fem;

TEST(BC_Loads, ConditionStateFamilyIsolation) {
    bc::ConditionState manager;
    auto load         = std::make_shared<bc::CLoad>();
    auto other_load   = std::make_shared<bc::CLoad>();
    auto support      = std::make_shared<bc::Support>();

    EXPECT_TRUE(manager.add(bc::CLOAD, load));
    EXPECT_TRUE(manager.add(bc::SUPPORT, support));

    EXPECT_TRUE(manager.contains(bc::CLOAD, load));
    EXPECT_TRUE(manager.contains(bc::SUPPORT, support));
    EXPECT_FALSE(manager.contains(bc::SUPPORT, load));
    EXPECT_FALSE(manager.contains(bc::CLOAD, other_load));

    EXPECT_FALSE(manager.add(bc::CLOAD, load));
    EXPECT_EQ(manager.get(bc::CLOAD).size(), 1u);

    EXPECT_TRUE(manager.remove(bc::CLOAD, load));
    EXPECT_FALSE(manager.remove(bc::CLOAD, load));
    EXPECT_FALSE(manager.contains(bc::CLOAD, load));
    EXPECT_TRUE(manager.contains(bc::SUPPORT, support));

    EXPECT_TRUE(manager.remove(bc::SUPPORT, support));
    EXPECT_TRUE(manager.get(bc::SUPPORT).empty());
}

TEST(BC_Loads, ConditionStateCopiesOnlyMembership) {
    bc::ConditionState original;
    auto load = std::make_shared<bc::CLoad>();
    load->values_[0] = Precision(100);
    original.add(bc::CLOAD, load);

    // A state copy has independent membership, but shares immutable definitions.
    auto copied = original;
    EXPECT_TRUE(copied.contains(bc::CLOAD, load));
    copied.remove(bc::CLOAD, load);
    EXPECT_TRUE(original.contains(bc::CLOAD, load));
    EXPECT_FALSE(copied.contains(bc::CLOAD, load));
}

TEST(BC_Loads, StaticHistoryUsesAmplitudeOnlyForNewLoads) {
    model::Model mdl;
    mdl.set_node(0, 0, 0, 0);
    mdl.compile();

    auto region = std::make_shared<model::NodeRegion>("NODE");
    region->add(0);

    // The nonlinear step-time history acts on newly activated loads only.
    // A continued pointer must retain its nominal load even though its
    // original amplitude would otherwise change the intermediate force.
    auto amplitude = std::make_shared<bc::Amplitude>("RAMP");
    amplitude->add_sample(Precision(0),   Precision(0));
    amplitude->add_sample(Precision(0.5), Precision(0.25));
    amplitude->add_sample(Precision(1),   Precision(1));

    auto old_load = std::make_shared<bc::CLoad>();
    old_load->region_    = region;
    old_load->values_[0] = Precision(100);
    old_load->amplitude_ = amplitude;

    auto new_load = std::make_shared<bc::CLoad>();
    new_load->region_    = region;
    new_load->values_[0] = Precision(200);
    new_load->amplitude_ = amplitude;

    bc::ConditionState initial;
    bc::ConditionState target;
    initial.add(bc::CLOAD, old_load);
    target.add(bc::CLOAD, new_load);

    const auto at = [&](Precision time, Precision progress) {
        return mdl.build_load_matrix(initial, target, time, progress, model::SystemDofs{}, nullptr)(0, 0);
    };

    // Replacement: old load ramps down linearly, new load follows A(t).
    EXPECT_NEAR(at(Precision(0),   Precision(0)),   Precision(100), 1e-12);
    EXPECT_NEAR(at(Precision(0.5), Precision(0.5)), Precision(100), 1e-12);
    EXPECT_NEAR(at(Precision(1),   Precision(1)),   Precision(200), 1e-12);

    // Intersection: assemble the old load once at full magnitude and ignore
    // its stored amplitude without modifying the shared physical object.
    target.remove(bc::CLOAD, new_load);
    target.add(bc::CLOAD, old_load);
    EXPECT_NEAR(at(Precision(0),   Precision(0)),   Precision(100), 1e-12);
    EXPECT_NEAR(at(Precision(0.5), Precision(0.5)), Precision(100), 1e-12);
    EXPECT_NEAR(at(Precision(1),   Precision(1)),   Precision(100), 1e-12);
    EXPECT_EQ(old_load->amplitude_, amplitude);
}

TEST(BC_Loads, StaticIntersectionCombinesContinuedRemovedAndAddedLoads) {
    model::Model mdl;
    mdl.set_node(0, 0, 0, 0);
    mdl.compile();

    auto region = std::make_shared<model::NodeRegion>("NODE");
    region->add(0);

    auto amplitude = std::make_shared<bc::Amplitude>("RAMP");
    amplitude->add_sample(Precision(0),   Precision(0));
    amplitude->add_sample(Precision(0.5), Precision(0.25));
    amplitude->add_sample(Precision(1),   Precision(1));

    auto continued = std::make_shared<bc::CLoad>();
    continued->region_    = region;
    continued->values_[0] = Precision(100);
    continued->amplitude_ = amplitude;

    auto removed = std::make_shared<bc::CLoad>();
    removed->region_    = region;
    removed->values_[0] = Precision(80);

    auto added = std::make_shared<bc::CLoad>();
    added->region_    = region;
    added->values_[0] = Precision(60);
    added->amplitude_ = amplitude;

    bc::ConditionState initial;
    bc::ConditionState target;
    initial.add(bc::CLOAD, continued);
    initial.add(bc::CLOAD, removed);
    target.add(bc::CLOAD, continued);
    target.add(bc::CLOAD, added);

    // f(t) = 100 + (1 - lambda) * 80 + A(t) * 60.
    const auto at = [&](Precision time, Precision progress) {
        return mdl.build_load_matrix(initial, target, time, progress, model::SystemDofs{}, nullptr)(0, 0);
    };
    EXPECT_NEAR(at(Precision(0),   Precision(0)),   Precision(180), 1e-12);
    EXPECT_NEAR(at(Precision(0.5), Precision(0.5)), Precision(155), 1e-12);
    EXPECT_NEAR(at(Precision(1),   Precision(1)),   Precision(160), 1e-12);
}

TEST(BC_Loads, DynamicTargetKeepsNonzeroAndZeroAmplitudeEndpoints) {
    model::Model mdl;
    mdl.set_node(0, 0, 0, 0);
    mdl.compile();

    auto region = std::make_shared<model::NodeRegion>("NODE");
    region->add(0);

    auto amplitude = std::make_shared<bc::Amplitude>("PULSE");
    amplitude->add_sample(Precision(0), Precision(2));
    amplitude->add_sample(Precision(1), Precision(0));
    amplitude->add_sample(Precision(2), Precision(1));

    auto load = std::make_shared<bc::CLoad>();
    load->region_ = region;
    load->values_[0] = Precision(100);
    load->amplitude_ = amplitude;

    bc::ConditionState target;
    target.add(bc::CLOAD, load);

    const auto at = [&](Precision time) {
        // The final flag matches transient/harmonic build_target_load_matrix().
        return mdl.build_load_matrix(
            bc::ConditionState{}, target, time, Precision(1), model::SystemDofs{}, nullptr)(0, 0);
    };
    EXPECT_NEAR(at(Precision(0)), Precision(200), 1e-12);
    EXPECT_NEAR(at(Precision(0.5)), Precision(100), 1e-12);
    EXPECT_NEAR(at(Precision(1)), Precision(0), 1e-12);
    EXPECT_NEAR(at(Precision(2)), Precision(100), 1e-12);
}

TEST(BC_Loads, ImplicitStepLoadsUseComplementaryProgress) {
    model::Model mdl;
    mdl.set_node(0, 0, 0, 0);
    mdl.compile();

    auto region = std::make_shared<model::NodeRegion>("NODE");
    region->add(0);

    auto old_load = std::make_shared<bc::CLoad>();
    old_load->region_   = region;
    old_load->values_[0] = Precision(100);

    auto new_load = std::make_shared<bc::CLoad>();
    new_load->region_   = region;
    new_load->values_[0] = Precision(200);

    bc::ConditionState initial;
    bc::ConditionState target;
    initial.add(bc::CLOAD, old_load);
    target.add(bc::CLOAD, new_load);

    const auto start = mdl.build_load_matrix(
        initial, target, Precision(0), Precision(0), model::SystemDofs{}, nullptr);
    const auto middle = mdl.build_load_matrix(
        initial, target, Precision(0.5), Precision(0.5), model::SystemDofs{}, nullptr);
    const auto end = mdl.build_load_matrix(
        initial, target, Precision(1), Precision(1), model::SystemDofs{}, nullptr);

    EXPECT_NEAR(start(0, 0), 100, 1e-12);
    EXPECT_NEAR(middle(0, 0), 150, 1e-12);
    EXPECT_NEAR(end(0, 0), 200, 1e-12);
}

TEST(BC_Loads, HistoryReplacesOnlySelectedSource) {
    io::reader::Parser parser;

    auto region = std::make_shared<model::NodeRegion>("TEST");
    region->add(0);

    auto original = std::make_shared<bc::CLoad>();
    original->region_     = region;
    original->values_     = Vec6(NAN, NAN, NAN, NAN, NAN, NAN);
    original->values_[0]  = 100;

    auto unrelated = std::make_shared<bc::CLoad>(*original);

    auto other_dof = std::make_shared<bc::CLoad>(*original);
    other_dof->values_    = Vec6(NAN, NAN, NAN, NAN, NAN, NAN);
    other_dof->values_[1] = 300;

    parser.conditions().modify(bc::CLOAD, "NSET:A:DOF:1", {original});
    parser.conditions().modify(bc::CLOAD, "NSET:B:DOF:1", {unrelated});
    parser.conditions().modify(bc::CLOAD, "NSET:A:DOF:2", {other_dof});

    auto replacement = std::make_shared<bc::CLoad>(*original);
    replacement->values_[0] = 200;
    parser.conditions().modify(bc::CLOAD, "NSET:A:DOF:1", {replacement});

    EXPECT_FALSE(parser.conditions().target().contains(bc::CLOAD, original));
    EXPECT_TRUE(parser.conditions().target().contains(bc::CLOAD, unrelated));
    EXPECT_TRUE(parser.conditions().target().contains(bc::CLOAD, other_dof));

    parser.conditions().clear(bc::CLOAD);
    EXPECT_TRUE(parser.conditions().target().get(bc::CLOAD).empty());
}

TEST(ConditionHistory, SourceReplacementAndStepLifecycle) {
    bc::ConditionHistory history;
    const auto a = std::make_shared<bc::CLoad>();
    const auto b = std::make_shared<bc::CLoad>();
    const auto c = std::make_shared<bc::CLoad>();
    const auto root = std::make_shared<bc::CLoad>();
    const auto trial = std::make_shared<bc::CLoad>();
    const auto collector = std::make_shared<bc::CLoad>();

    history.modify(bc::CLOAD, "A:DOF:1", {a,b});
    history.modify(bc::CLOAD, "A:DOF:2", {c});
    history.begin();
    EXPECT_TRUE(history.initial().get(bc::CLOAD).empty());
    history.select(bc::CLOAD, collector);
    history.select(bc::CLOAD, collector);
    EXPECT_EQ(history.target().get(bc::CLOAD).size(), 3u);
    history.finalize();
    EXPECT_EQ(history.target().get(bc::CLOAD).size(), 4u);
    history.commit();

    // Root edits do not change the last accepted initial state.
    history.modify(bc::CLOAD, "A:DOF:1", {root});
    history.begin();
    EXPECT_EQ(history.initial().get(bc::CLOAD).size(), 4u);
    EXPECT_TRUE(history.initial().contains(bc::CLOAD, a));
    EXPECT_TRUE(history.initial().contains(bc::CLOAD, b));
    EXPECT_TRUE(history.initial().contains(bc::CLOAD, collector));
    EXPECT_EQ(history.target().get(bc::CLOAD).size(), 2u);
    EXPECT_TRUE(history.target().contains(bc::CLOAD, root));
    EXPECT_TRUE(history.target().contains(bc::CLOAD, c));
    EXPECT_FALSE(history.target().contains(bc::CLOAD, collector));

    // OP=NEW removes only inherited sources, not a just-modified source.
    history.modify(bc::CLOAD, "A:DOF:1", {trial});
    history.clear(bc::CLOAD);
    EXPECT_EQ(history.target().get(bc::CLOAD).size(), 1u);
    EXPECT_TRUE(history.target().contains(bc::CLOAD, trial));
    history.discard();

    // Perturbation edits are rolled back, including source membership,
    // but previous root changes remain.
    EXPECT_TRUE(history.target().contains(bc::CLOAD, root));
    EXPECT_TRUE(history.target().contains(bc::CLOAD, c));
    EXPECT_TRUE(history.target().contains(bc::CLOAD, collector));
    EXPECT_FALSE(history.target().contains(bc::CLOAD, trial));
    history.begin();
    history.clear(bc::CLOAD);
    EXPECT_TRUE(history.target().get(bc::CLOAD).empty());
    history.finalize();
    history.commit();
    history.begin();
    EXPECT_TRUE(history.initial().get(bc::CLOAD).empty());
    history.discard();
    history.reset();
    EXPECT_TRUE(history.target().get(bc::CLOAD).empty());
    EXPECT_FALSE(history.in_step());
}

TEST(ConditionHistory, SharedPhysicalPointerSurvivesIndependentSourcesAndCollectors) {
    bc::ConditionHistory history;
    const auto shared = std::make_shared<bc::CLoad>();
    const auto replacement = std::make_shared<bc::CLoad>();
    history.modify(bc::CLOAD, "A", {shared});
    history.modify(bc::CLOAD, "B", {shared});
    history.begin();
    history.select(bc::CLOAD, shared);
    history.finalize();
    ASSERT_EQ(history.target().get(bc::CLOAD).size(), 1u);
    history.commit();

    history.begin();
    history.modify(bc::CLOAD, "A", {replacement});
    EXPECT_EQ(history.target().get(bc::CLOAD).size(), 2u);
    EXPECT_TRUE(history.target().contains(bc::CLOAD, shared));
    history.clear(bc::CLOAD);
    EXPECT_EQ(history.target().get(bc::CLOAD).size(), 1u);
    EXPECT_TRUE(history.target().contains(bc::CLOAD, replacement));
    history.finalize();
    history.commit();
    EXPECT_FALSE(history.target().contains(bc::CLOAD, shared));
}

TEST(ConditionHistory, RepeatedReplacementAndClearPreserveOriginalSources) {
    bc::ConditionHistory history;
    const auto a1 = std::make_shared<bc::CLoad>();
    const auto a2 = std::make_shared<bc::CLoad>();
    const auto b = std::make_shared<bc::CLoad>();
    const auto c = std::make_shared<bc::CLoad>();
    const auto intermediate = std::make_shared<bc::CLoad>();
    const auto replacement = std::make_shared<bc::CLoad>();
    const auto other_family = std::make_shared<bc::Support>();

    // Step 1: commit two independent sources, including a split source.
    history.begin();
    history.modify(bc::CLOAD, "A", {a1, a2});
    history.modify(bc::CLOAD, "B", {b});
    history.modify(bc::SUPPORT, "A", {other_family});
    history.finalize();
    history.commit();

    // Step 2: replace A twice, clear inherited B, then reintroduce B.
    history.begin();
    history.modify(bc::CLOAD, "A", {intermediate});
    history.modify(bc::CLOAD, "A", {replacement});
    history.clear(bc::CLOAD);
    history.modify(bc::CLOAD, "B", {c});
    history.clear(bc::CLOAD);
    history.finalize();
    EXPECT_EQ(history.initial().get(bc::CLOAD).size(), 3u);
    EXPECT_EQ(history.target().get(bc::CLOAD).size(), 2u);
    EXPECT_TRUE(history.target().contains(bc::CLOAD, replacement));
    EXPECT_TRUE(history.target().contains(bc::CLOAD, c));
    EXPECT_FALSE(history.target().contains(bc::CLOAD, intermediate));
    EXPECT_TRUE(history.target().contains(bc::SUPPORT, other_family));
    history.discard();

    // Both source entries return, with every original fragment.
    EXPECT_EQ(history.target().get(bc::CLOAD).size(), 3u);
    EXPECT_TRUE(history.target().contains(bc::CLOAD, a1));
    EXPECT_TRUE(history.target().contains(bc::CLOAD, a2));
    EXPECT_TRUE(history.target().contains(bc::CLOAD, b));

    // Step 3: a clear before modification preserves the replacement.
    history.begin();
    history.clear(bc::CLOAD);
    history.modify(bc::CLOAD, "A", {replacement});
    history.finalize();
    history.commit();
    history.begin();
    EXPECT_EQ(history.initial().get(bc::CLOAD).size(), 1u);
    EXPECT_TRUE(history.initial().contains(bc::CLOAD, replacement));
    EXPECT_TRUE(history.initial().contains(bc::SUPPORT, other_family));
    history.discard();
}

TEST(ConditionHistory, CommittedSelectionsDoNotDuplicateDirectLifetime) {
    bc::ConditionHistory history;
    const auto shared = std::make_shared<bc::CLoad>();
    const auto selected_only = std::make_shared<bc::CLoad>();
    history.modify(bc::CLOAD, "A", {shared});
    history.begin();
    history.select(bc::CLOAD, shared);
    history.select(bc::CLOAD, selected_only);
    history.finalize();
    history.commit();

    // Clearing the direct source outside the step must not resurrect its
    // overlapping selection, but an independent selection stays visible.
    history.clear(bc::CLOAD);
    EXPECT_FALSE(history.target().contains(bc::CLOAD, shared));
    EXPECT_TRUE(history.target().contains(bc::CLOAD, selected_only));

    history.begin();
    EXPECT_TRUE(history.initial().contains(bc::CLOAD, shared));
    EXPECT_TRUE(history.initial().contains(bc::CLOAD, selected_only));
    EXPECT_TRUE(history.target().get(bc::CLOAD).empty());
    history.discard();
    EXPECT_TRUE(history.target().contains(bc::CLOAD, selected_only));
}

TEST(BC_Loads, CLoadAdditiveOverlap) {
    model::Model mdl;
    mdl.set_node(0, 0,0,0);
    mdl.set_node(1, 1,0,0);
    mdl.compile();

    // Define the reusable named group independently of solve selection
    const auto collector = mdl._data->load_cols.activate("L1");

    auto r0 = std::make_shared<model::NodeRegion>("R0");
    r0->add(0);

    auto L1 = std::make_shared<bc::CLoad>();
    L1->region_ = r0;
    L1->values_ = Vec6(NAN, NAN, NAN, NAN, NAN, NAN);
    L1->values_[0] = 1.5;
    collector->add(L1);

    auto L2 = std::make_shared<bc::CLoad>();
    L2->region_ = r0;
    L2->values_ = Vec6(NAN, NAN, NAN, NAN, NAN, NAN);
    L2->values_[0] = 2.0;
    collector->add(L2);

    // Collector entries belong to a step target, not the compiled model.
    bc::ConditionState target;
    for (const auto& condition : *collector) {
        target.add(bc::CLOAD, condition);
    }
    const model::Field bc = mdl.build_load_matrix(
        bc::ConditionState{}, target, Precision(1), Precision(1), model::SystemDofs{}, nullptr);

    EXPECT_NEAR(bc(0,0), 3.5, 1e-12);
    EXPECT_NEAR(bc(1,0), 0.0, 1e-12);
}

TEST(BC_Loads, VLoadDoesNotScaleByDensity) {
    model::Model mdl;
    mdl.set_node(0, 0.0, 0.0, 0.0);
    mdl.set_node(1, 1.0, 0.0, 0.0);
    mdl.set_node(2, 1.0, 1.0, 0.0);
    mdl.set_node(3, 0.0, 1.0, 0.0);
    mdl.set_node(4, 0.0, 0.0, 1.0);
    mdl.set_node(5, 1.0, 0.0, 1.0);
    mdl.set_node(6, 1.0, 1.0, 1.0);
    mdl.set_node(7, 0.0, 1.0, 1.0);
    mdl.set_element<model::C3D8>(0, 0, 1, 2, 3, 4, 5, 6, 7);

    auto material = std::make_shared<material::Material>("MAT");
    material->set_density(7.0);
    mdl.add_material(material);

    const auto part = mdl._data->parts.get();
    ASSERT_NE(part, nullptr);

    auto section = std::make_shared<SolidSection>();
    section->material_ = material;
    section->region_   = part->elem_sets.get(SET_ELEM_ALL);
    mdl.add_section(section);
    mdl.compile();

    auto region = std::make_shared<model::ElementRegion>("SOLID");
    region->add(mdl.compiled_element_id(0));

    bc::VLoad load;
    load.region_ = region;
    load.values_ = Vec3(2.0, 0.0, 0.0);

    model::Field           rhs{"RHS", model::FieldDomain::NODE, 8, 6};
    constraint::Equations  equations{};
    model::SystemDofs      system_dof_ids{};
    TripletList            matrix{};

    rhs.set_zero();
    load.apply(*mdl._data, rhs, nullptr, equations, system_dof_ids, matrix, Precision(1));

    Precision total_x = 0.0;
    for (Index node = 0; node < 8; ++node) {
        total_x += rhs(node, 0);
    }

    // Unit volume times 2 force/volume gives a total force of 2 independent of density.
    EXPECT_NEAR(total_x, 2.0, 1e-12);
}

TEST(BC_Loads, InertialLoadScalesByDensityAndAmplitude) {
    model::Model mdl;
    mdl.set_node(0, 0.0, 0.0, 0.0);
    mdl.set_node(1, 1.0, 0.0, 0.0);
    mdl.set_node(2, 1.0, 1.0, 0.0);
    mdl.set_node(3, 0.0, 1.0, 0.0);
    mdl.set_node(4, 0.0, 0.0, 1.0);
    mdl.set_node(5, 1.0, 0.0, 1.0);
    mdl.set_node(6, 1.0, 1.0, 1.0);
    mdl.set_node(7, 0.0, 1.0, 1.0);
    mdl.set_element<model::C3D8>(0, 0, 1, 2, 3, 4, 5, 6, 7);

    auto material = std::make_shared<material::Material>("MAT");
    material->set_density(7.0);
    mdl.add_material(material);

    const auto part = mdl._data->parts.get();
    ASSERT_NE(part, nullptr);

    auto section = std::make_shared<SolidSection>();
    section->material_ = material;
    section->region_   = part->elem_sets.get(SET_ELEM_ALL);
    mdl.add_section(section);
    mdl.compile();

    auto region = std::make_shared<model::ElementRegion>("SOLID");
    region->add(mdl.compiled_element_id(0));

    auto amplitude = std::make_shared<bc::Amplitude>("HALF", bc::Interpolation::Linear);
    amplitude->add_sample(0.0, 0.0);
    amplitude->add_sample(1.0, 0.5);

    bc::InertialLoad load;
    load.region_     = region;
    load.center_acc_ = Vec3(-2.0, 0.0, 0.0);
    load.amplitude_  = amplitude;

    model::Field           rhs{"RHS", model::FieldDomain::NODE, 8, 6};
    constraint::Equations  equations{};
    model::SystemDofs      system_dof_ids{};
    TripletList            matrix{};

    rhs.set_zero();
    load.apply(*mdl._data, rhs, nullptr, equations, system_dof_ids, matrix, Precision(0.5));

    Precision total_x = 0.0;
    for (Index node = 0; node < 8; ++node) {
        total_x += rhs(node, 0);
    }

    // Unit volume, density 7 and acceleration 2 give 14 force; the caller scales by 0.5.
    EXPECT_NEAR(total_x, 7.0, 1e-12);

    rhs.set_zero();
    load.apply(*mdl._data, rhs, nullptr, equations, system_dof_ids, matrix, Precision(1));
    total_x = 0.0;
    for (Index node = 0; node < 8; ++node) {
        total_x += rhs(node, 0);
    }
    EXPECT_NEAR(total_x, 14.0, 1e-12);
}

TEST(BC_Loads, InertialLoadIncludesPointMassesWhenEnabled) {
    model::Model mdl;
    mdl.set_node(0, 0.0, 0.0, 0.0);
    mdl.compile();

    // Native nodal point masses are auxiliary elements in compiled node space
    auto region  = std::make_shared<model::ElementRegion>("POINT_MASSES");
    auto section = std::make_shared<PointMassSection>(region, 2.0);
    for (const Index node : *mdl._data->node_sets.get("NALL")) {
        const Index id = -1 - static_cast<Index>(mdl._data->point_elements.size());
        region->add(id);
        auto point = std::make_shared<model::PointElement>(id, std::array<Index, 1>{node});
        point->_model_data = mdl._data.get();
        point->set_section(section);
        mdl._data->point_elements.push_back(point);
    }
    mdl._data->initialize_element_enumeration();

    bc::InertialLoad load;
    load.region_     = std::make_shared<model::ElementRegion>("EMPTY_REGION");
    load.center_     = Vec3::Zero();
    load.center_acc_ = Vec3(1.0, 0.0, 0.0);
    load.omega_      = Vec3::Zero();
    load.alpha_      = Vec3::Zero();

    model::Field           rhs{"RHS", model::FieldDomain::NODE, 1, 6};
    constraint::Equations  equations{};
    model::SystemDofs      system_dof_ids{};
    TripletList            matrix{};

    rhs.set_zero();

    load.consider_point_masses_ = false;
    load.apply(*mdl._data, rhs, nullptr, equations, system_dof_ids, matrix, Precision(1));
    EXPECT_NEAR(rhs(0, 0), 0.0, 1e-12);

    rhs.set_zero();
    load.consider_point_masses_ = true;
    load.apply(*mdl._data, rhs, nullptr, equations, system_dof_ids, matrix, Precision(1));
    EXPECT_NEAR(rhs(0, 0), -2.0, 1e-12);
    EXPECT_NEAR(rhs(0, 1), 0.0, 1e-12);
    EXPECT_NEAR(rhs(0, 2), 0.0, 1e-12);
}

TEST(BC_Loads, InertiaReliefBalancesPointMassOnlyModel) {
    model::Model mdl;
    mdl.set_node(0, -1.0, 0.0, 0.0);
    mdl.set_node(1,  1.0, 0.0, 0.0);
    mdl.compile();

    // Native nodal point masses are auxiliary elements in compiled node space
    auto region  = std::make_shared<model::ElementRegion>("POINT_MASSES");
    auto section = std::make_shared<PointMassSection>(region, 1.0);
    for (const Index node : *mdl._data->node_sets.get("NALL")) {
        const Index id = -1 - static_cast<Index>(mdl._data->point_elements.size());
        region->add(id);
        auto point = std::make_shared<model::PointElement>(id, std::array<Index, 1>{node});
        point->_model_data = mdl._data.get();
        point->set_section(section);
        mdl._data->point_elements.push_back(point);
    }
    mdl._data->initialize_element_enumeration();

    model::Field global_load{"GLOBAL_LOAD", model::FieldDomain::NODE, 2, 6};
    global_load.set_zero();
    global_load(0, 0) = 1.0;
    global_load(1, 0) = 1.0;

    apply_inertia_relief(*mdl._data, global_load, true);

    EXPECT_NEAR(global_load(0, 0), 0.0, 1e-10);
    EXPECT_NEAR(global_load(1, 0), 0.0, 1e-10);
}


TEST(BC_Loads, FollowerPressureRequiresLoadTangentAtZeroLoadFactor) {
    model::Model mdl;
    mdl.set_node(0, 0., 0., 0.);
    mdl.compile();

    // Validate even at zero scale, before integrating an empty region.
    auto follower = std::make_shared<bc::PLoad>();
    follower->pressure_ = Precision(1);
    follower->follower_ = true;
    follower->region_ = std::make_shared<model::SurfaceRegion>("EMPTY");
    bc::ConditionState target;
    target.add(bc::PLOAD, follower);

    model::SystemDofs indices(1, 6);
    indices.numerate();
    EXPECT_THROW(
        mdl.build_load_matrix(bc::ConditionState{}, target,
                              Precision(0), Precision(0), indices, nullptr),
        std::runtime_error);

    TripletList load_tangent;
    EXPECT_NO_THROW(
        mdl.build_load_matrix(bc::ConditionState{}, target,
                              Precision(0), Precision(0), indices, &load_tangent));
    EXPECT_TRUE(load_tangent.empty());
}

TEST(BC_Loads, FollowerPressureIsRejectedByTransientLoadBasis) {
    model::Model mdl;
    mdl.set_node(0, 0., 0., 0.);
    mdl.compile();

    // An empty surface isolates load validation from pressure integration.
    auto pressure = std::make_shared<bc::PLoad>();
    pressure->pressure_ = Precision(1);
    pressure->region_ = std::make_shared<model::SurfaceRegion>("EMPTY");

    bc::ConditionState target;
    target.add(bc::PLOAD, pressure);

    // Standard pressure can be preassembled as a time-invariant load basis.
    EXPECT_EQ(mdl.build_load_basis(target).size(), 1u);

    // Follower pressure must not be silently frozen by GPU Newmark's
    // load-basis path (even if no surfaces are present).
    pressure->follower_ = true;
    EXPECT_THROW(mdl.build_load_basis(target), std::runtime_error);
}


// Finite differences are used only as an independent regression oracle.
// Production pressure forces and tangents are integrated analytically.

// Use finite differences only as an independent oracle for the analytic
// local pressure tangent; production integration never differences forces.
TEST(BC_Loads, AnalyticalPressureTangentMatchesFiniteDifferences) {
    const auto check = [](const model::SurfaceInterface& surface) {
        const Index count = surface.n_nodes;
        const DynamicMatrix local = surface.node_coords_natural();
        model::Field positions("PRESSURE_POSITIONS", model::FieldDomain::NODE, count, 6);
        positions.set_zero();
        for (Index i = 0; i < count; ++i) {
            const Precision r = local(i, 0), s = local(i, 1);
            positions(i, 0) = Precision(1.1) * r + Precision(0.07) * s + Precision(0.06) * r * s;
            positions(i, 1) = Precision(0.13) * r + Precision(0.9) * s + Precision(0.04) * r * r;
            positions(i, 2) = Precision(0.21) * r - Precision(0.11) * s +
                              Precision(0.12) * r * s + Precision(0.05) * s * s;
        }

        const Precision pressure = Precision(2.3);
        DynamicVector forces;
        DynamicMatrix tangent;
        surface.integrate_pressure(positions, pressure, forces, &tangent);

        for (Index j = 0; j < count; ++j) {
            for (Index d = 0; d < 3; ++d) {
                const Precision original = positions(j, d);
                const Precision h = Precision(1e-6);
                DynamicVector plus, minus;
                positions(j, d) = original + h;
                surface.integrate_pressure(positions, pressure, plus, nullptr);
                positions(j, d) = original - h;
                surface.integrate_pressure(positions, pressure, minus, nullptr);
                positions(j, d) = original;
                for (Index i = 0; i < count; ++i) {
                    for (Index k = 0; k < 3; ++k) {
                        const Precision numerical =
                            (plus(3 * i + k) - minus(3 * i + k)) / (Precision(2) * h);
                        EXPECT_NEAR(tangent(3 * i + k, 3 * j + d), numerical, 2e-6);
                    }
                }
            }
        }
    };

    check(model::Surface3({0, 1, 2}));
    check(model::Surface4({0, 1, 2, 3}));
    check(model::Surface6({0, 1, 2, 3, 4, 5}));
    check(model::Surface8({0, 1, 2, 3, 4, 5, 6, 7}));
}
