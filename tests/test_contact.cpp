/**
 * Regression tests for node-to-surface and surface-to-surface penalty contact.
 */
#include "../src/constraints/types/contact_node_to_surface.h"
#include "../src/constraints/types/contact_surface_to_surface.h"
#include "../src/model/geometry/surface/surface3.h"
#include "../src/model/model_data.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <memory>

namespace {
using namespace fem;

struct ContactEvaluation {
    DynamicVector force;
    SparseMatrix  tangent;
};

template<typename ContactType>
ContactEvaluation evaluate(const ContactType& contact, model::ModelData& data, model::SystemDofs& dofs, Index n_nodes) {
    model::NodeData force("CONTACT", model::FieldDomain::NODE, n_nodes, 6);
    TripletList     entries;
    contact.assemble(dofs, data, force, entries);

    SparseMatrix tangent(dofs.size(), dofs.size());
    tangent.setFromTriplets(entries.begin(), entries.end());
    return {dofs.reduce(force), std::move(tangent)};
}

// Master triangle in z = 0 with normal +z and one slave node above it
struct NodeContactTest : testing::Test {
    model::ModelData          data;
    model::SystemDofs         dofs  {4, 6};
    model::SurfaceRegion::Ptr master = std::make_shared<model::SurfaceRegion>("MASTER");
    model::NodeRegion::Ptr    slave  = std::make_shared<model::NodeRegion>("SLAVE");

    std::unique_ptr<constraint::NodeToSurfaceContact> contact;

    void SetUp() override {
        data.positions = std::make_shared<model::Field>("POSITION", model::FieldDomain::NODE, 4, 6);
        (*data.positions)(1, 0) = 2;
        (*data.positions)(2, 1) = 2;
        (*data.positions)(3, 0) = Precision(0.5);
        (*data.positions)(3, 1) = Precision(0.5);
        data.surfaces.push_back(std::make_shared<model::Surface3>(std::array<Index, 3>{0, 1, 2}));
        master->add(0);
        slave->add(3);
        slave->add(3); // Repeated entries must not double the nodal penalty
        for (Index n = 0; n < 4; ++n)
            for (Index d = 0; d < 3; ++d)
                dofs.activate(n, d);
        dofs.numerate();
        contact = std::make_unique<constraint::NodeToSurfaceContact>(
            master, slave, Precision(10), Precision(100), Precision(0), false);
    }

    ContactEvaluation evaluate_contact() { return evaluate(*contact, data, dofs, 4); }

    void set_gap(Precision gap) { (*data.positions)(3, 2) = gap; }
};

TEST_F(NodeContactTest, ZeroGapSuppliesOnlyClosedSideTangent) {
    set_gap(0);
    const auto e = evaluate_contact();
    EXPECT_NEAR(e.force.norm(), 0, 1e-8);
    EXPECT_NEAR(e.tangent.coeff(dofs(3, 2), dofs(3, 2)), 100, 1e-5);
    EXPECT_NEAR(e.tangent.coeff(dofs(3, 0), dofs(3, 0)), 0, 1e-6);
}

TEST_F(NodeContactTest, CompressiveNodalForceAndReopening) {
    set_gap(Precision(-0.2));
    const auto closed = evaluate_contact();
    EXPECT_NEAR(closed.force(dofs(3, 2)), -20, 1e-5);
    EXPECT_NEAR(closed.force(dofs(0, 2)),  10, 1e-5);
    EXPECT_NEAR(closed.force(dofs(1, 2)),   5, 1e-5);
    EXPECT_NEAR(closed.force(dofs(2, 2)),   5, 1e-5);
    EXPECT_NEAR(closed.force.sum(),         0, 1e-5);

    set_gap(Precision(0.1));
    const auto open = evaluate_contact();
    EXPECT_NEAR(open.force.norm(), 0, 1e-8);
    EXPECT_EQ  (open.tangent.nonZeros(), 0);
}

TEST_F(NodeContactTest, AnalyticalTangentMatchesFiniteDifference) {
    set_gap(Precision(-0.2));
    const auto      base = evaluate_contact();
    const Precision h    = sizeof(Precision) == sizeof(double) ? Precision(1e-6) : Precision(1e-3);
    const Precision tol  = sizeof(Precision) == sizeof(double) ? Precision(1e-5) : Precision(0.15);

    for (Index node = 0; node < 4; ++node) {
        for (Index d = 0; d < 3; ++d) {
            Precision&      x        = (*data.positions)(node, d);
            const Precision original = x;
            x = original + h;
            const DynamicVector plus = evaluate_contact().force;
            x = original - h;
            const DynamicVector minus = evaluate_contact().force;
            x = original;

            const DynamicVector fd       = (plus - minus) / (Precision(2) * h);
            const DynamicVector analytic = base.tangent.col(dofs(node, d));
            EXPECT_LT((fd - analytic).norm(), tol) << "node " << node << " component " << d;
        }
    }
}

TEST_F(NodeContactTest, ProjectionOutsideFinitePatchDoesNotAct) {
    set_gap(Precision(-0.2));
    (*data.positions)(3, 0) = 3;
    const auto e = evaluate_contact();
    EXPECT_NEAR(e.force.norm(), 0, 1e-8);
    EXPECT_EQ  (e.tangent.nonZeros(), 0);
}

// Large master triangle in z = 0 (normal +z) below a small slave triangle (normal -z)
struct SurfaceContactTest : testing::Test {
    model::ModelData          data;
    model::SystemDofs         dofs  {6, 6};
    model::SurfaceRegion::Ptr master = std::make_shared<model::SurfaceRegion>("MASTER");
    model::SurfaceRegion::Ptr slave  = std::make_shared<model::SurfaceRegion>("SLAVE");

    std::unique_ptr<constraint::SurfaceToSurfaceContact> contact;

    void SetUp() override {
        data.positions = std::make_shared<model::Field>("POSITION", model::FieldDomain::NODE, 6, 6);
        auto& X = *data.positions;
        X(0, 0) = -1; X(0, 1) = -1;
        X(1, 0) =  3; X(1, 1) = -1;
        X(2, 0) = -1; X(2, 1) =  3;
        X(4, 1) =  1;
        X(5, 0) =  1;
        data.surfaces.push_back(std::make_shared<model::Surface3>(std::array<Index, 3>{0, 1, 2}));
        data.surfaces.push_back(std::make_shared<model::Surface3>(std::array<Index, 3>{3, 4, 5}));
        master->add(0);
        slave ->add(1);
        for (Index n = 0; n < 6; ++n)
            for (Index d = 0; d < 3; ++d)
                dofs.activate(n, d);
        dofs.numerate();
        contact = std::make_unique<constraint::SurfaceToSurfaceContact>(
            master, slave, Precision(1e30), Precision(100), Precision(0), false);
    }

    ContactEvaluation evaluate_contact() { return evaluate(*contact, data, dofs, 6); }

    void set_gap(Precision gap) {
        for (Index node = 3; node < 6; ++node) (*data.positions)(node, 2) = gap;
    }
};

TEST_F(SurfaceContactTest, UniformPenetrationGivesPenaltyPressure) {
    // Total force eps * |g| * A with A = 0.5, balanced between slave and master
    set_gap(Precision(-0.1));
    const auto e = evaluate_contact();

    Precision slave_force  = 0;
    Precision master_force = 0;
    for (Index node = 0; node < 3; ++node) master_force += e.force(dofs(node, 2));
    for (Index node = 3; node < 6; ++node) slave_force  += e.force(dofs(node, 2));

    EXPECT_NEAR(slave_force,  -5, 1e-8);
    EXPECT_NEAR(master_force,  5, 1e-8);
    for (Index node = 3; node < 6; ++node) {
        EXPECT_NEAR(e.force(dofs(node, 0)), 0, 1e-10);
        EXPECT_NEAR(e.force(dofs(node, 1)), 0, 1e-10);
    }
}

TEST_F(SurfaceContactTest, OpenInterfaceIsInactive) {
    set_gap(Precision(0.1));
    const auto e = evaluate_contact();
    EXPECT_NEAR(e.force.norm(), 0, 1e-12);
    EXPECT_EQ  (e.tangent.nonZeros(), 0);
}

TEST_F(SurfaceContactTest, TangentIsSymmetricAndMatchesNormalMotion) {
    set_gap(Precision(-0.1));
    const auto      base = evaluate_contact();
    const Precision h    = sizeof(Precision) == sizeof(double) ? Precision(1e-6) : Precision(1e-3);
    const Precision tol  = sizeof(Precision) == sizeof(double) ? Precision(1e-5) : Precision(0.15);

    const DynamicMatrix K = DynamicMatrix(base.tangent);
    EXPECT_LT((K - K.transpose()).norm(), 1e-10 * std::max(Precision(1), K.norm()));

    // Normal slave motion changes neither the master normal nor the overlap to
    // first order, so the frozen-geometry tangent is exact for these columns
    for (Index node = 3; node < 6; ++node) {
        Precision&      z        = (*data.positions)(node, 2);
        const Precision original = z;
        z = original + h;
        const DynamicVector plus = evaluate_contact().force;
        z = original - h;
        const DynamicVector minus = evaluate_contact().force;
        z = original;

        const DynamicVector fd       = (plus - minus) / (Precision(2) * h);
        const DynamicVector analytic = base.tangent.col(dofs(node, 2));
        EXPECT_LT((fd - analytic).norm(), tol) << "node " << node;
    }
}

} // namespace
