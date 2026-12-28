/**
 * @file test_state.cpp
 * @brief Tests ownership and initialization of the model State.
 */

#include "../src/material/elasticity.h"
#include "../src/model/model.h"
#include "../src/model/state.h"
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

/**
 * @brief Builds a model with one element of two integration points.
 *
 * @param material Material assigned to the element.
 * @return Model with enumerated element layouts.
 */
model::Model build_model(const std::shared_ptr<material::Material>& material) {
    model::Model model;
    model._data = std::make_shared<model::ModelData>();
    model._data->elements.resize(1);

    auto section       = std::make_shared<TestSection>();
    section->material_ = material;

    auto element         = std::make_shared<TestElement>(0);
    element->_model_data = model._data.get();
    element->set_section(section);

    model._data->elements[0] = element;
    model._data->initialize_element_enumeration();
    return model;
}

} // namespace

TEST(State, StepBeginInitializesAndKeepsMaterialHistory) {
    auto material = std::make_shared<material::Material>("STATEFUL");
    material->set_elasticity<StatefulElasticity>();
    auto model = build_model(material);

    // A default state has no history until the step begins
    model::State state;
    EXPECT_EQ(state.material.rows(), 0);
    model.step_begin(state);

    // Four material points with three state values each, one value per row
    EXPECT_EQ(state.material.domain, model::FieldDomain::ELEMENT_MP);
    EXPECT_EQ(state.material.rows(), 12);
    EXPECT_EQ(state.material.components(), 1);

    const auto& element = model._data->elements[0];
    for (Index ip = 0; ip < 2; ++ip) {
        for (Index mp = 0; mp < 2; ++mp) {
            const Precision* values = element->material_state(state.material, ip, mp);
            EXPECT_EQ(values[0], Precision(1));
            EXPECT_EQ(values[1], Precision(2));
            EXPECT_EQ(values[2], Precision(3));
        }
    }

    // A following step continues the existing history
    element->material_state(state.material, 1, 0)[1] = Precision(7);
    model.step_begin(state);
    EXPECT_EQ(element->material_state(state.material, 1, 0)[1], Precision(7));
}

TEST(State, CopiesOwnIndependentHistory) {
    auto material = std::make_shared<material::Material>("STATEFUL");
    material->set_elasticity<StatefulElasticity>();
    auto model = build_model(material);

    model::State accepted;
    model.step_begin(accepted);

    // Trial values never reach the accepted state
    const auto&  element = model._data->elements[0];
    model::State trial   = accepted;
    element->material_state(trial.material, 1, 0)[1] = Precision(7);
    EXPECT_EQ(element->material_state(accepted.material, 1, 0)[1], Precision(2));

    // Accepting the trial exchanges both states
    std::swap(accepted, trial);
    EXPECT_EQ(element->material_state(accepted.material, 1, 0)[1], Precision(7));
    EXPECT_EQ(element->material_state(trial.material   , 1, 0)[1], Precision(2));
}

TEST(State, ReferenceKeepsHistoryAtZeroDisplacement) {
    model::Field temperature("T", model::FieldDomain::NODE, 1, 1);
    temperature(0, 0) = Precision(20);

    model::State state;
    state.displacement       = model::Field("U", model::FieldDomain::NODE, 1, 6);
    state.displacement(0, 0) = Precision(3);
    state.material           = model::Field("M", model::FieldDomain::ELEMENT_MP, 1, 1);
    state.material(0, 0)     = Precision(5);

    const model::State reference = state.reference(temperature);
    EXPECT_EQ(reference.displacement(0, 0), Precision(0));
    EXPECT_EQ(reference.material    (0, 0), Precision(5));
    EXPECT_EQ(reference.temperature(0, 0), Precision(20));
    EXPECT_FALSE(state.temperature);
    EXPECT_EQ(state.displacement    (0, 0), Precision(3));
}

TEST(State, StatelessMaterialsOwnNoHistoryValues) {
    auto model = build_model(std::make_shared<material::Material>("STATELESS"));

    model::State state;
    model.step_begin(state);
    EXPECT_EQ(state.material.domain, model::FieldDomain::ELEMENT_MP);
    EXPECT_EQ(state.material.rows(), 0);
}

TEST(State, OptionalFieldsHaveValueSemantics) {
    model::State accepted;
    EXPECT_TRUE(accepted.temperature.empty());
    EXPECT_FALSE(accepted.temperature);
    EXPECT_FALSE(accepted.velocity);
    EXPECT_FALSE(accepted.acceleration);
    model::Field zero_rows("EMPTY", model::FieldDomain::NODE, 0, 1);
    EXPECT_FALSE(zero_rows);

    accepted.temperature  = model::Field("T", model::FieldDomain::NODE, 1, 1);
    accepted.velocity     = model::Field("V", model::FieldDomain::NODE, 1, 6);
    accepted.acceleration = model::Field("A", model::FieldDomain::NODE, 1, 6);
    // Allocated, zero-valued fields are not empty.
    EXPECT_TRUE(accepted.temperature);
    EXPECT_TRUE(accepted.velocity);
    EXPECT_TRUE(accepted.acceleration);

    model::State trial = accepted;
    trial.temperature(0, 0)  = Precision(100);
    trial.velocity(0, 0)     = Precision(2);
    trial.acceleration(0, 0) = Precision(3);
    EXPECT_EQ(accepted.temperature(0, 0),  Precision(0));
    EXPECT_EQ(accepted.velocity(0, 0),     Precision(0));
    EXPECT_EQ(accepted.acceleration(0, 0), Precision(0));

    std::swap(accepted, trial);
    EXPECT_EQ(accepted.temperature(0, 0),  Precision(100));
    EXPECT_EQ(accepted.velocity(0, 0),     Precision(2));
    EXPECT_EQ(accepted.acceleration(0, 0), Precision(3));
}
