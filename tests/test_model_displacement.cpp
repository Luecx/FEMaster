#include "../src/model/model.h"

#include <gtest/gtest.h>

using namespace fem;

TEST(ModelDisplacement, TotalDisplacementAndReset) {
    model::Model model;
    model.set_node(0, 1, 2, 3);
    model.set_node(1, -4, 5, 6);
    model.compile();

    const auto positions = model._data->state.positions;
    EXPECT_EQ(model._data->get_field("POSITION"), positions);
    EXPECT_NE(model._data->positions_reference, positions);
    const auto reference = *model._data->positions_reference;
    const auto initial = model.get_displacement();

    model::Field u("DISPLACEMENT", model::FieldDomain::NODE, 2, 6);
    for (Index node = 0; node < u.rows(); ++node) {
        for (Index dof = 0; dof < u.components(); ++dof) {
            EXPECT_EQ(initial(node, dof), 0);
            u(node, dof) = Precision(node + 1) * Precision(dof + 1) / 8;
        }
    }

    // Repeated assignment represents total, not incremental, displacement.
    model.set_displacement(u);
    model.set_displacement(u);
    const auto recovered = model.get_displacement();

    for (Index node = 0; node < u.rows(); ++node) {
        for (Index dof = 0; dof < u.components(); ++dof) {
            EXPECT_EQ((*positions)(node, dof),
                      dof < 3 ? reference(node, dof) + u(node, dof) : u(node, dof));
            EXPECT_EQ(recovered(node, dof), u(node, dof));
            EXPECT_EQ((*model._data->positions_reference)(node, dof), reference(node, dof));
        }
    }

    model.reset_displacement();
    const auto reset = model.get_displacement();
    EXPECT_EQ(model._data->state.positions, positions);
    EXPECT_EQ(positions->name, "POSITION");

    for (Index node = 0; node < u.rows(); ++node) {
        for (Index dof = 0; dof < u.components(); ++dof) {
            EXPECT_EQ((*positions)(node, dof), reference(node, dof));
            EXPECT_EQ(reset(node, dof), 0);
        }
    }
}
