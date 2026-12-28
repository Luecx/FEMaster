/**
 * @file test_loadcase_lifecycle.cpp
 * @brief Tests the common load-case lifecycle and the shared constraint builder.
 *
 * The lifecycle tests use a probe load case that records the order of its
 * hooks. The constraint-builder tests check the incremental right-hand side
 * C (u - u_0) = d - C u_0 on a single two-DOF equation.
 *
 * @see loadcase::LoadCase::run
 * @see loadcase::tools::ConstraintBuilder
 *
 * @author Finn Eggers
 * @date 20.12.2026
 */

#include "../src/constraints/types/equation.h"
#include "../src/core/config.h"
#include "../src/loadcase/loadcase.h"
#include "../src/loadcase/tools/constraint_builder.h"

#include <gtest/gtest.h>

#include <stdexcept>
#include <string>
#include <vector>

using namespace fem;

namespace {

/**
 * @brief Restores the datacheck flag of the global configuration.
 */
struct DatacheckGuard {
    bool previous = global_config.datacheck_only;
    ~DatacheckGuard() { global_config.datacheck_only = previous; }
};

/**
 * @brief Load case that records the order in which its hooks are called.
 */
struct ProbeLoadCase : loadcase::LoadCase {
    // Recorded hook calls and failure switch for execute()
    mutable std::vector<std::string> calls;
    bool                             fail = false;

    std::string type_name() const override { return "PROBE"; }

protected:
    void validate() const override { calls.push_back("validate"); }
    void prepare ()       override { calls.push_back("prepare" ); }
    void finish  ()       noexcept override { calls.push_back("finish"); }

    void execute() override {
        calls.push_back("execute");
        if (fail) throw std::runtime_error("probe failure");
    }
};

/**
 * @brief Builds a two-node DOF map with the x-translation of both nodes active.
 *
 * @return Numerated DOF map with two active components.
 */
model::SystemDofs two_x_dofs() {
    model::SystemDofs dofs(2, 6);
    dofs.activate(0, 0);
    dofs.activate(1, 0);
    dofs.numerate();
    return dofs;
}

} // namespace

TEST(LoadCaseLifecycle, DatacheckOnlyValidates) {
    // Enable datacheck mode for this test only
    DatacheckGuard guard;
    global_config.datacheck_only = true;

    // A datacheck never initializes the step
    model::Model  model;
    ProbeLoadCase analysis;
    analysis.model = &model;
    analysis.run();

    EXPECT_EQ(analysis.calls, (std::vector<std::string>{"validate"}));
}

TEST(LoadCaseLifecycle, FinishRunsOnSuccessAndFailure) {
    // Run the full lifecycle on a compiled model without elements
    DatacheckGuard guard;
    global_config.datacheck_only = false;

    model::Model model;
    model.set_node(0, 0.0, 0.0, 0.0);
    model.compile();

    ProbeLoadCase analysis;
    analysis.model = &model;

    const std::vector<std::string> expected = {"validate", "prepare", "execute", "finish"};

    // Successful execution
    analysis.run();
    EXPECT_EQ(analysis.calls, expected);

    // A throwing execute() still reaches finish() and rethrows
    analysis.calls.clear();
    analysis.fail = true;
    EXPECT_THROW(analysis.run(), std::runtime_error);
    EXPECT_EQ(analysis.calls, expected);
}

TEST(ConstraintBuilder, OffsetMakesSatisfiedEquationHomogeneous) {
    // Equation u_0x + u_1x = 3, already satisfied by the base displacement
    const auto            dofs      = two_x_dofs();
    constraint::Equations equations = {constraint::Equation({{0, 0, 1}, {1, 0, 1}}, 3)};

    model::Field base("BASE", model::FieldDomain::NODE, 2, 6);
    base.set_zero();
    base(0, 0) = 1;
    base(1, 0) = 2;

    // Offset to C (u - u_0) = d - C u_0 = 0
    loadcase::tools::ConstraintBuilder constraints(dofs, equations);
    constraints.offset(base);

    const auto transformer = constraints.build(2, constraint::ConstraintTransformer::Method::Elimination);
    EXPECT_TRUE(transformer->feasible   ());
    EXPECT_TRUE(transformer->homogeneous());
    EXPECT_EQ  (transformer->unknowns   (), 1);
}

TEST(ConstraintBuilder, WithoutOffsetKeepsAbsoluteRhs) {
    // Same equation without an offset stays inhomogeneous
    const auto            dofs      = two_x_dofs();
    constraint::Equations equations = {constraint::Equation({{0, 0, 1}, {1, 0, 1}}, 3)};

    loadcase::tools::ConstraintBuilder constraints(dofs, equations);

    const auto transformer = constraints.build(2, constraint::ConstraintTransformer::Method::Elimination);
    EXPECT_TRUE (transformer->feasible   ());
    EXPECT_FALSE(transformer->homogeneous());
    EXPECT_EQ   (transformer->unknowns   (), 1);
}

TEST(LoadCaseLifecycle, InitialVelocityAndResumedRates) {
    DatacheckGuard guard;
    global_config.datacheck_only = false;

    model::Model model;
    model.set_node(0, 0.0, 0.0, 0.0);
    model.compile();
    model._data->initial_velocity = std::make_shared<model::Field>(
        "V0", model::FieldDomain::NODE, 1, 6);
    (*model._data->initial_velocity)(0, 0) = Precision(2);

    ProbeLoadCase analysis;
    analysis.model = &model;
    analysis.resume = false;
    analysis.prepare_state();
    analysis.run();
    EXPECT_EQ(analysis.state.velocity(0, 0), Precision(2));

    analysis.state.velocity(0, 0) = Precision(5);
    analysis.state.acceleration = model::Field("A", model::FieldDomain::NODE, 1, 6);
    analysis.state.acceleration(0, 0) = Precision(3);
    analysis.resume = true;
    analysis.prepare_state();
    analysis.run();
    EXPECT_EQ(analysis.state.velocity(0, 0), Precision(5));
    EXPECT_EQ(analysis.state.acceleration(0, 0), Precision(3));
    EXPECT_EQ((*model._data->initial_velocity)(0, 0), Precision(2));

    analysis.resume = false;
    analysis.prepare_state();
    EXPECT_EQ(analysis.state.velocity(0, 0), Precision(2));
    EXPECT_FALSE(analysis.state.acceleration);
}
