/**
 * @file test_data.cpp
 * @brief Tests generic fields, dictionaries and compile-time model enumeration.
 */

#include "../src/data/dict.h"
#include "../src/data/field.h"
#include "../src/data/region.h"
#include "../src/model/model.h"
#include "../src/model/truss/truss.h"

#include <cmath>
#include <gtest/gtest.h>

using namespace fem;

TEST(Data_Field, InitAndAccess) {
    model::Field field("F", model::FieldDomain::NODE, 2, 3);
    field.fill_nan();
    EXPECT_TRUE(std::isnan(field(0, 0)));

    field.set_zero();
    field(0, 0) = 1.5;
    field(0, 1) = -2.0;
    field(0, 2) = 3.0;

    auto row = field.row_vec3(0);
    EXPECT_DOUBLE_EQ(row(0), 1.5);
    EXPECT_DOUBLE_EQ(row(1), -2.0);
    EXPECT_DOUBLE_EQ(row(2), 3.0);

    Eigen::Map<RowMatrix> view(field.data(), field.rows(), field.components());
    view(1, 2) = 4.25;
    EXPECT_DOUBLE_EQ(field(1, 2), 4.25);

    field.set_ones();
    EXPECT_DOUBLE_EQ(field(0, 0), 1.0);
}

TEST(Data_FieldLayout, NestedLevelsUseLocalOffsets) {
    // element 0 with 2 ips of 1 mp, element 1 with 1 ip of 3 mps
    model::FieldLayout layout(2);
    layout.split({2, 1}).split({1, 1, 3});

    ASSERT_EQ(layout.levels(), 3);
    EXPECT_EQ(layout.leaves(), 5);

    // elements: leaf offsets relative to the root and ip ranges
    const auto& elements = layout.level(0);
    EXPECT_EQ(elements.offset(0), 0);
    EXPECT_EQ(elements.offset(1), 2);
    EXPECT_EQ(elements.child_begin(1), 2);
    EXPECT_EQ(elements.child_end  (1), 3);

    // ips: leaf offsets restart at zero for every element
    const auto& ips = layout.level(1);
    EXPECT_EQ(ips.offset(0), 0);
    EXPECT_EQ(ips.offset(1), 1);
    EXPECT_EQ(ips.offset(2), 0);
    EXPECT_EQ(ips.child_begin(2), 2);
    EXPECT_EQ(ips.child_end  (2), 5);

    // leaf ranges of the outermost entries
    EXPECT_TRUE(layout.level(2).is_leaf());
    EXPECT_EQ(layout.leaf_begin(1), 2);
    EXPECT_EQ(layout.leaf_count(0), 2);
    EXPECT_EQ(layout.leaf_count(1), 3);
}

TEST(Data_FieldLayout, EqualityIsStructural) {
    model::FieldLayout a(2);
    model::FieldLayout b(2);
    model::FieldLayout c(2);
    a.split({2, 1});
    b.split({2, 1});
    c.split({1, 2});

    EXPECT_TRUE (a == b);
    EXPECT_FALSE(a == c);
}

TEST(Data_Field, NestedViewsShareStorage) {
    // element 0 with 2 ips of 1 mp, element 1 with 1 ip of 3 mps
    auto layout = std::make_shared<model::FieldLayout>(2);
    layout->split({2, 1}).split({1, 1, 3});

    model::Field field("F", model::FieldDomain::ELEMENT_MP, layout, 2);
    ASSERT_EQ(field.rows(), 5);

    // element 1 covers leaves 2..4, its only ip holds three material points
    auto element = field.view(1);
    ASSERT_TRUE(static_cast<bool>(element));
    EXPECT_EQ(element.domain(), model::FieldDomain::ELEMENT_MP);
    EXPECT_EQ(element.size(), 1);
    EXPECT_EQ(element.leaves(), 3);
    EXPECT_EQ(element.components(), 2);

    auto ip = element[0];
    EXPECT_EQ(ip.size(), 3);
    ip(2, 1) = 7.0;
    EXPECT_DOUBLE_EQ(field(4, 1), 7.0);
    EXPECT_DOUBLE_EQ(field(3, 1), 0.0);

    // single-leaf views expose their components
    ip[1](0) = -1.0;
    EXPECT_DOUBLE_EQ(field(3, 0), -1.0);

    // read-only views address the same values
    const auto& const_field = field;
    const auto  read        = const_field.view(1)[0][2];
    EXPECT_DOUBLE_EQ(read(1), 7.0);
}

TEST(Data_Field, FlatLayoutViewsSelectSingleRows) {
    model::Field field("F", model::FieldDomain::ELEMENT, 3, 2);
    field.view(2)(1) = 5.0;
    EXPECT_DOUBLE_EQ(field(2, 1), 5.0);
    EXPECT_EQ(field.view().size(), 3);
}

TEST(Data_Field, EntriesWithoutLeavesGiveEmptyViews) {
    // the second material point owns no state values
    auto layout = std::make_shared<model::FieldLayout>(1);
    layout->split({2}).split({3, 0});

    model::Field state("STATE", model::FieldDomain::ELEMENT_MP, layout, 1);
    EXPECT_EQ(state.rows(), 3);
    EXPECT_EQ(state.view(0)[0].leaves(), 3);
    EXPECT_FALSE(static_cast<bool>(state.view(0)[1]));
}

TEST(Data_Field, IntegrationPointProjectionsAreComponentIndependent) {
    model::Model model;
    for (Index i = 0; i < 4; ++i)
        model.set_node(i, Precision(i), 0.0, 0.0);
    model.set_element<model::T3>(0, 0, 1);
    model.set_element<model::T3>(1, 2, 3);
    model.compile();

    auto ip = model._data->create_field_("ARBITRARY", model::FieldDomain::ELEMENT_IP, 2);
    ASSERT_EQ(ip.rows(), 2);
    ip(0, 0) = 2.0;
    ip(0, 1) = -3.0;

    const auto nodal = ip.ip_extrapolate(*model._data);
    const auto avg = ip.ip_avg(*model._data, "AVERAGE");
    EXPECT_EQ(nodal.name, ip.name);
    EXPECT_EQ(avg.name, "AVERAGE");
    EXPECT_EQ(nodal.domain, model::FieldDomain::ELEMENT_NODAL);
    EXPECT_EQ(avg.domain, model::FieldDomain::ELEMENT);
    ASSERT_EQ(nodal.rows(), 4);
    ASSERT_EQ(avg.rows(), 2);
    EXPECT_EQ(nodal.components(), 2);
    EXPECT_EQ(avg.components(), 2);
    for (Index i = 0; i < 2; ++i) {
        EXPECT_DOUBLE_EQ(nodal(i, 0), 2.0);
        EXPECT_DOUBLE_EQ(nodal(i, 1), -3.0);
    }
    EXPECT_DOUBLE_EQ(avg(0, 0), 2.0);
    EXPECT_DOUBLE_EQ(avg(0, 1), -3.0);
    EXPECT_TRUE(nodal.is_nan_row(2));
    EXPECT_TRUE(nodal.is_nan_row(3));
    EXPECT_TRUE(avg.is_nan_row(1));
}

TEST(Data_Dict, StringDictAndRegion) {
    model::Dict<model::NodeRegion> dict;

    EXPECT_FALSE(dict.has("A"));

    auto a = dict.create("A");
    ASSERT_TRUE(a);
    EXPECT_TRUE(dict.has("A"));
    EXPECT_EQ(a->name, std::string("A"));
    EXPECT_EQ(a->size(), 0);

    auto again = dict.activate("A");
    EXPECT_EQ(again.get(), a.get());

    dict.remove("A");
    EXPECT_FALSE(dict.has("A"));
}

TEST(Data_ModelData, SemanticDictionariesSurviveCompile) {
    model::Model model;

    model.add_part("P");
    const auto part = model._data->parts.get();
    ASSERT_NE(part, nullptr);

    model.set_node(10, 0.0, 0.0, 0.0);
    model.set_node(20, 1.0, 0.0, 0.0);
    model.set_element<model::T3>(30, 10, 20);
    model.add_instance("I", "P", Vec3{2.0, 0.0, 0.0});

    const auto parts_before     = model._data->parts.get("P");
    const auto instances_before = model._data->instances.get("I");

    model.compile();

    EXPECT_EQ(model._data->parts.get("P"), parts_before);
    EXPECT_EQ(model._data->instances.get("I"), instances_before);
    EXPECT_EQ(model._data->parts.get("P"), part);
    ASSERT_NE(model._data->instances.get("I"), nullptr);
    EXPECT_EQ(model._data->instances.get("I")->part, part);
    EXPECT_EQ(model.compiled_node_id(10, "I"), 0);
    EXPECT_EQ(model.compiled_node_id(20, "I"), 1);
}

TEST(Data_ModelData, ElementLayoutsAreBuiltFromCompiledSparseIds) {
    model::Model model;

    model.set_node(10, 0.0, 0.0, 0.0);
    model.set_node(20, 1.0, 0.0, 0.0);
    model.set_node(30, 2.0, 0.0, 0.0);
    model.set_node(40, 3.0, 0.0, 0.0);

    model.set_element<model::T3>(20, 10, 20);
    model.set_element<model::T3>(70, 30, 40);

    EXPECT_EQ(model._data->element_nodal_layout, nullptr);
    EXPECT_EQ(model._data->element_ip_layout, nullptr);

    model.compile();

    ASSERT_NE(model._data->element_nodal_layout, nullptr);
    ASSERT_NE(model._data->element_ip_layout, nullptr);
    EXPECT_EQ(model._data->elements.size(), 2u);

    // two nodes and one integration point per truss
    const auto& nodal = *model._data->element_nodal_layout;
    const auto& ip    = *model._data->element_ip_layout;
    EXPECT_EQ(nodal.leaf_begin(0), 0);
    EXPECT_EQ(nodal.leaf_begin(1), 2);
    EXPECT_EQ(nodal.leaves(), 4);
    EXPECT_EQ(ip.leaf_begin(0), 0);
    EXPECT_EQ(ip.leaf_begin(1), 1);
    EXPECT_EQ(ip.leaves(), 2);

    // elements know their entry in the element layouts
    EXPECT_EQ(model._data->elements[1]->field_entry, 1);

    EXPECT_EQ(model.compiled_element_id(20), 0);
    EXPECT_EQ(model.compiled_element_id(70), 1);
}
