/**
 * Regression tests for explicit node-to-surface contact.
 * No mortar integration, area weighting or multiplier update may enter this path.
 */
#include "../src/constraints/types/contact.h"
#include "../src/model/model_data.h"
#include "../src/model/geometry/surface/surface3.h"

#include <gtest/gtest.h>
#include <array>
#include <memory>

namespace {
using namespace fem;

struct NodeContactTest : testing::Test {
    model::ModelData data;
    model::SystemDofs dofs{4, 6};
    model::SurfaceRegion::Ptr master = std::make_shared<model::SurfaceRegion>("MASTER");
    model::NodeRegion::Ptr slave = std::make_shared<model::NodeRegion>("SLAVE");
    std::unique_ptr<constraint::Contact> contact;

    void SetUp() override {
        data.positions = std::make_shared<model::Field>("POSITION", model::FieldDomain::NODE, 4, 6);
        (*data.positions)(1, 0) = 2;
        (*data.positions)(2, 1) = 2;
        (*data.positions)(3, 0) = Precision(0.5);
        (*data.positions)(3, 1) = Precision(0.5);
        data.surfaces.push_back(std::make_shared<model::Surface3>(std::array<Index,3>{0,1,2}));
        master->add(0);
        slave->add(3);
        slave->add(3); // Repeated entries must not double the nodal penalty.
        for (Index n = 0; n < 4; ++n)
            for (Index d = 0; d < 3; ++d)
                dofs.activate(n, d);
        dofs.numerate();
        contact = std::make_unique<constraint::Contact>(
            master, slave, Precision(10), Precision(100), Precision(0), false);
    }

    struct Evaluation {
        DynamicVector force;
        SparseMatrix tangent;
    };

    Evaluation evaluate() {
        model::NodeData force("CONTACT", model::FieldDomain::NODE, 4, 6);
        TripletList entries;
        contact->assemble(dofs, data, force, entries);
        SparseMatrix tangent(dofs.size(), dofs.size());
        tangent.setFromTriplets(entries.begin(), entries.end());
        return {dofs.reduce(force), std::move(tangent)};
    }

    void set_gap(Precision gap) { (*data.positions)(3, 2) = gap; }
};

TEST_F(NodeContactTest, ZeroGapSuppliesOnlyClosedSideTangent) {
    set_gap(0);
    const auto e = evaluate();
    EXPECT_NEAR(e.force.norm(), 0, 1e-8);
    EXPECT_NEAR(e.tangent.coeff(dofs(3, 2), dofs(3, 2)), 100, 1e-5);
    EXPECT_NEAR(e.tangent.coeff(dofs(3, 0), dofs(3, 0)), 0, 1e-6);
}

TEST_F(NodeContactTest, CompressiveNodalForceAndReopening) {
    set_gap(Precision(-0.2));
    const auto closed = evaluate();
    EXPECT_NEAR(closed.force(dofs(3, 2)), -20, 1e-5);
    EXPECT_NEAR(closed.force(dofs(0, 2)), 10, 1e-5);
    EXPECT_NEAR(closed.force(dofs(1, 2)), 5, 1e-5);
    EXPECT_NEAR(closed.force(dofs(2, 2)), 5, 1e-5);
    EXPECT_NEAR(closed.force.sum(), 0, 1e-5);
    EXPECT_FALSE(contact->update_augmented_lagrange());
    EXPECT_FALSE(contact->adapt_penalty());
    EXPECT_NEAR(contact->current_penalty(), 100, 1e-6);
    set_gap(Precision(0.1));
    const auto open = evaluate();
    EXPECT_NEAR(open.force.norm(), 0, 1e-8);
    EXPECT_EQ(open.tangent.nonZeros(), 0);
}

TEST_F(NodeContactTest, AnalyticalTangentMatchesFiniteDifference) {
    set_gap(Precision(-0.2));
    const auto base = evaluate();
    const Precision h = sizeof(Precision) == sizeof(double) ? Precision(1e-6) : Precision(1e-3);
    const Precision tol = sizeof(Precision) == sizeof(double) ? Precision(1e-5) : Precision(0.15);
    for (Index node = 0; node < 4; ++node) {
        for (Index d = 0; d < 3; ++d) {
            Precision& x = (*data.positions)(node, d);
            const Precision original = x;
            x = original + h;
            const DynamicVector plus = evaluate().force;
            x = original - h;
            const DynamicVector minus = evaluate().force;
            x = original;
            const DynamicVector fd = (plus - minus) / (Precision(2) * h);
            const DynamicVector analytic = base.tangent.col(dofs(node, d));
            EXPECT_LT((fd - analytic).norm(), tol)
                << "node " << node << " component " << d;
        }
    }
}

TEST_F(NodeContactTest, ProjectionOutsideFinitePatchDoesNotAct) {
    set_gap(Precision(-0.2));
    (*data.positions)(3, 0) = 3;
    const auto e = evaluate();
    EXPECT_NEAR(e.force.norm(), 0, 1e-8);
    EXPECT_EQ(e.tangent.nonZeros(), 0);
}
} // namespace
