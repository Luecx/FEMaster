/**
 * @file qspt.h
 * @brief Declares the four-node quadrilateral shear-panel element.
 *
 * QSPT stores only topology and geometry definitions persistently. Its shear
 * state, stiffness data and density-dependent quantities are evaluated from the
 * compiled model state when requested.
 */

#pragma once

#include "shell.h"
#include "../geometry/surface/surface4.h"

namespace fem::model {

/**
 * @brief Four-node membrane shear-panel element.
 *
 * QSPT is a linear shear-panel formulation. Its nonlinear structural callback
 * therefore evaluates the same linear internal force `K u` and returns the
 * constant tangent `K`; no geometric stiffness or persistent material trial
 * state is generated.
 */
struct QSPT : ShellElement<4> {
    using NodeCoords      = StaticMatrix<4, 3>;
    using ShapeFunction   = StaticVector<4>;
    using ShapeDerivative = StaticMatrix<4, 2>;
    using MassMatrix      = StaticMatrix<12, 12>;
    using StiffnessMatrix = StaticMatrix<12, 12>;

    struct ShearState {
        StaticVector<4>          q = StaticVector<4>::Zero();
        StaticVector<12>         fn = StaticVector<12>::Zero();
        std::array<Precision, 4> edge_lengths {};
        Precision                flexibility = Precision(0);
    };

    Surface4                      geometry;
    math::quadrature::Quadrature integration_scheme_;

    QSPT(Index p_elem_id, std::array<Index, 4> p_node_ids);

    // Rebuild the concrete element from id and connectivity only. Geometry and
    // quadrature definitions are recreated by the ordinary QSPT constructor.
    ElementPtr copy() const override { return std::make_shared<QSPT>(elem_id, node_ids); }

    std::string type_name() const override { return "QSPT"; }

    SurfacePtr surface(Index surface_id) override;
    Precision  volume() override;
    MapMatrix  evaluate(
        const State& previous,
        State&       base,
        const State& target,
        Precision*   tangent,
        Precision*   geometric_tangent,
        NodeData*    internal_force
    ) override;
    MapMatrix  mass(Precision* buffer) override;
    const math::quadrature::Quadrature& integration_scheme() const override;

    Index  num_ip() const override { return 1; }
    ElDofs dofs() const override { return ElDofs{true, true, true, false, false, false}; }

    bool compute_shear_flow(Field&       shear_flow,
                            const State& previous,
                            const Field& displacement) override;

    Precision integrate_scalar_field(bool scale_by_density, const ScalarField& field) override;
    Vec3      integrate_vector_field(bool scale_by_density, const VecField& field) override;
    void      integrate_vector_field(Field& node_loads,
                                     bool scale_by_density,
                                     const VecField& field) override;
    Mat3      integrate_tensor_field(bool scale_by_density, const TenField& field) override;

    // Shape-function products consistent with the nodal field integration
    DynamicMatrix integrate_shape_products(bool scale_by_density) override;

    void compute_compliance(State& reference, const Field& displacement, Field& result) override;

private:
    struct GeometryData {
        NodeCoords               coords = NodeCoords::Zero();
        std::array<Vec3, 4>      midpoints {};
        std::array<Vec3, 4>      edges {};
        std::array<Precision, 4> edge_lengths {};
        Precision                h12 = Precision(0);
        Precision                h13 = Precision(0);
        Precision                h23 = Precision(0);
        Precision                h24 = Precision(0);
        Precision                h34 = Precision(0);
        Precision                h31 = Precision(0);
        Precision                area = Precision(0);
    };

    GeometryData     geometry_data();
    ShearState       shear_state(const State& previous);
    StiffnessMatrix  stiffness_impl(const State& previous);
    MassMatrix       mass_impl();
    Precision        effective_density();
    Precision        effective_shear_modulus(const State& previous);
    StaticVector<12> displacement_vector(const Field& displacement);
};

} // namespace fem::model
