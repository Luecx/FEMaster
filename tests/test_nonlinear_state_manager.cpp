/**
 * @file test_nonlinear_state_manager.cpp
 * @brief Tests nonlinear material-state ownership and lifecycle transitions.
 */

#include "../src/loadcase/tools/nonlinear_state_manager.h"
#include "../src/material/elasticity.h"
#include "../src/model/model.h"
#include "../src/section/section.h"

#include <gtest/gtest.h>

#include <array>
#include <memory>
#include <string>
#include <utility>

namespace {

using namespace fem;

struct StatefulElasticity final : material::Elasticity {
    void evaluate_impl(
        const GreenLagrangeStrain&,
        const Precision*,
        Precision*,
        PK2Stress&,
        Mat6*
    ) const override {
        FAIL() << "State management test must not evaluate material response";
    }

    Index state_size() const override {
        return 3;
    }

    void initialize_state(Precision* state) const override {
        state[0] = Precision(1);
        state[1] = Precision(2);
        state[2] = Precision(3);
    }
};

struct TestSection final : Section {
    // two material points per integration point
    Index num_mp_per_ip() const override {
        return 2;
    }

    Section::Ptr instantiate(model::ElementRegion::Ptr region,
                             const Mat3&               rotation,
                             const Vec3&               translation) const override {
        (void) rotation;
        (void) translation;
        auto copy     = std::make_shared<TestSection>(*this);
        copy->region_ = std::move(region);
        return copy;
    }

    void info() override {}

    std::string str() const override {
        return "TestSection";
    }
};

struct TestElement final : model::ElementInterface {
    std::array<Index, 1> node_ids{0};

    explicit TestElement(Index id)
        : ElementInterface(id) {}

    model::ElementPtr copy() const override {
        auto copy = std::make_shared<TestElement>(elem_id);
        copy->node_ids = node_ids;
        return copy;
    }

    ElDofs dofs() const override {
        return ElDofs{true, false, false, false, false, false};
    }

    Index dimensions() const override {
        return 1;
    }

    Index n_nodes() const override {
        return 1;
    }

    Index num_ip() const override {
        return 2;
    }

    const Index* nodes() const override {
        return node_ids.data();
    }
};

TEST(NonlinearStateManager, SeparatesResetsAndCommitsMaterialState) {
    model::Model model;
    model._data = std::make_shared<model::ModelData>();
    model._data->elements.resize(1);

    auto material = std::make_shared<material::Material>("STATEFUL");
    material->set_elasticity<StatefulElasticity>();

    auto section = std::make_shared<TestSection>();
    section->material_ = material;

    auto element = std::make_shared<TestElement>(0);
    element->set_section(section);
    element->_model_data = model._data.get();
    model._data->elements[0] = element;
    model._data->initialize_element_enumeration();
    EXPECT_EQ(model._data->state.material_state_old, nullptr);
    EXPECT_EQ(model._data->state.material_state_new, nullptr);
    model.step_begin();

    auto enumerated_state_old = model._data->state.material_state_old;
    auto enumerated_state_new = model._data->state.material_state_new;

    model::Field::Ptr committed_state;
    model::Field::Ptr trial_state;

    {
        loadcase::tools::NonlinearStateManager state(model);

        ASSERT_NE(model._data->state.material_state_old, nullptr);
        ASSERT_NE(model._data->state.material_state_new, nullptr);
        EXPECT_NE(model._data->state.material_state_old, model._data->state.material_state_new);
        EXPECT_EQ(model._data->state.material_state_old, enumerated_state_old);
        EXPECT_EQ(model._data->state.material_state_new, enumerated_state_new);
        // four material points with three state values each, one value per row
        EXPECT_EQ(model._data->state.material_state_old->domain, model::FieldDomain::ELEMENT_MP);
        EXPECT_EQ(model._data->state.material_state_old->rows(), 12);
        EXPECT_EQ(model._data->state.material_state_old->components(), 1);
        EXPECT_EQ(model._data->state.material_state_old->layout(), model._data->state.material_state_new->layout());

        for (Index ip = 0; ip < 2; ++ip) {
            for (Index mp = 0; mp < 2; ++mp) {
                const Precision* old_values = element->material_state(*model._data->state.material_state_old, ip, mp);
                const Precision* new_values = element->material_state(*model._data->state.material_state_new, ip, mp);
                EXPECT_EQ(old_values[0], Precision(1));
                EXPECT_EQ(old_values[1], Precision(2));
                EXPECT_EQ(old_values[2], Precision(3));
                EXPECT_EQ(new_values[0], Precision(1));
                EXPECT_EQ(new_values[1], Precision(2));
                EXPECT_EQ(new_values[2], Precision(3));
            }
        }

        const Precision* old_state = element->material_state(*model._data->state.material_state_old, 1, 0);
        Precision*       new_state = element->material_state(*model._data->state.material_state_new, 1, 0);
        EXPECT_EQ(old_state[1], Precision(2));
        EXPECT_EQ(new_state[1], Precision(2));

        new_state[1] = Precision(99);
        EXPECT_EQ(old_state[1], Precision(2));
        // material point (1, 0) of the current state fields; commits swap the fields
        const auto value = [&](const model::Field::Ptr& field) -> Precision& {
            return element->material_state(*field, 1, 0)[1];
        };

        state.reset_material_state();
        EXPECT_EQ(value(model._data->state.material_state_new), Precision(2));

        value(model._data->state.material_state_new) = Precision(7);
        state.commit_material_state();
        EXPECT_EQ(value(model._data->state.material_state_old), Precision(7));
        EXPECT_EQ(value(model._data->state.material_state_new), Precision(7));

        value(model._data->state.material_state_new) = Precision(42);
        state.reset_material_state();
        EXPECT_EQ(value(model._data->state.material_state_old), Precision(7));
        EXPECT_EQ(value(model._data->state.material_state_new), Precision(7));

        committed_state = model._data->state.material_state_old;
        trial_state     = model._data->state.material_state_new;
    }

    EXPECT_EQ(model._data->state.material_state_old, committed_state);
    EXPECT_EQ(model._data->state.material_state_new, trial_state);
}

TEST(NonlinearStateManager, KeepsInitializedStateForStatelessMaterials) {
    model::Model model;
    model._data = std::make_shared<model::ModelData>();
    model._data->elements.resize(1);

    auto material = std::make_shared<material::Material>("STATELESS");

    auto section = std::make_shared<TestSection>();
    section->material_ = material;

    auto element = std::make_shared<TestElement>(0);
    element->set_section(section);
    element->_model_data = model._data.get();
    model._data->elements[0] = element;
    model._data->initialize_element_enumeration();
    EXPECT_EQ(model._data->state.material_state_old, nullptr);
    EXPECT_EQ(model._data->state.material_state_new, nullptr);
    model.step_begin();

    auto enumerated_state_old = model._data->state.material_state_old;
    auto enumerated_state_new = model._data->state.material_state_new;
    ASSERT_NE(enumerated_state_old, nullptr);
    ASSERT_NE(enumerated_state_new, nullptr);

    {
        loadcase::tools::NonlinearStateManager state(model);
        EXPECT_EQ(model._data->state.material_state_old, enumerated_state_old);
        EXPECT_EQ(model._data->state.material_state_new, enumerated_state_new);
    }

    EXPECT_EQ(model._data->state.material_state_old, enumerated_state_old);
    EXPECT_EQ(model._data->state.material_state_new, enumerated_state_new);
}

} // namespace
