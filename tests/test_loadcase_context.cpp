/**
 * @file test_loadcase_context.cpp
 * @brief Regression tests for shared analysis lifecycle and constraint setup.
 */

#include "../src/core/config.h"
#include "../src/loadcase/loadcase.h"
#include "../src/loadcase/tools/constraint_context.h"

#include <gtest/gtest.h>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace fem;

struct DatacheckGuard {
    bool old = global_config.datacheck_only;
    ~DatacheckGuard() { global_config.datacheck_only = old; }
};

struct ProbeLoadCase final : loadcase::LoadCase {
    mutable std::vector<std::string> calls;
    bool fail = false;

    std::string type_name() const override { return "PROBE"; }

protected:
    void validate() const override { calls.push_back("validate"); }
    void prepare() override { calls.push_back("prepare"); }
    void solve() override {
        calls.push_back("solve");
        if (fail) throw std::runtime_error("test failure");
    }
    void finish() noexcept override { calls.push_back("finish"); }
};

TEST(LoadCaseLifecycle, DatacheckOnlyValidates) {
    DatacheckGuard guard;
    global_config.datacheck_only = true;
    model::Model model;
    ProbeLoadCase analysis;
    analysis.model = &model;
    analysis.run();
    EXPECT_EQ(analysis.calls, (std::vector<std::string>{"validate"}));
}

TEST(LoadCaseLifecycle, FinishesSuccessfulAndFailedSolve) {
    DatacheckGuard guard;
    global_config.datacheck_only = false;
    model::Model model;
    model.set_node(0, 0, 0, 0);
    model.compile();
    ProbeLoadCase analysis;
    analysis.model = &model;

    analysis.run();
    const std::vector<std::string> expected{"validate", "prepare", "solve", "finish"};
    EXPECT_EQ(analysis.calls, expected);

    analysis.calls.clear();
    analysis.fail = true;
    EXPECT_THROW(analysis.run(), std::runtime_error);
    EXPECT_EQ(analysis.calls, expected);
}

TEST(ConstraintContext, CollectsLateAndOffsetsOnlySolverEquations) {
    model::Model model;
    model.set_node(0, 0, 0, 0);
    model.set_node(1, 1, 0, 0);
    model.compile();
    model._data->equations.emplace_back(
        std::initializer_list<constraint::EquationEntry>{{0, 0, 1}, {1, 0, 1}}, 2);

    bc::ConditionState target;
    using Context = loadcase::tools::ConstraintContext;
    Context context(model, target);
    ASSERT_EQ(context.dofs().size(), 2);

    EXPECT_ANY_THROW(context.build(2, Context::Transformer::Method::Elimination));

    // Collection reads the current definitions, not a constructor snapshot.
    model._data->equations.front().rhs = 3;
    context.collect();
    ASSERT_EQ(context.groups().others.size(), 1u);
    EXPECT_EQ(context.groups().others.front().rhs, 3);

    auto base = model._data->create_field_("BASE", model::FieldDomain::NODE, 6, false);
    base.set_zero();
    base(0, 0) = 1;
    base(1, 0) = 2;
    context.offset_rhs(base);
    // Keep absolute source equations for diagnostics and reaction recovery.
    EXPECT_EQ(context.groups().others.front().rhs, 3);

    auto transformer = context.build(2, Context::Transformer::Method::Elimination);
    EXPECT_TRUE(transformer->feasible());
    EXPECT_TRUE(transformer->homogeneous());
    EXPECT_EQ(transformer->unknowns(), 1);
}
} // namespace
