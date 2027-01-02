/**
 * @file gebt.h
 * @brief Declares the family of geometrically exact three-dimensional beams.
 *
 * `GEBT<N>` is a shear-flexible finite-rotation beam with `N` nodes and
 * Lagrange interpolation of degree `N - 1`. The mechanical state is evaluated
 * from the undeformed reference geometry and the supplied total nodal
 * displacement/rotation vectors.
 *
 * Shape functions come from the isoparametric line geometries, integration
 * points from the quadrature registry and finite-rotation derivatives from
 * `math::so3`. The element itself adds only the beam kinematics, the section
 * law and their consistent linearization.
 *
 * @see gebt.cpp
 * @see BeamElement
 *
 * @author Finn Eggers
 * @date 22.12.2026
 */

#pragma once

#include "beam.h"

#include "../../continuum/generalized/beam_generalized_strain.h"
#include "../../continuum/generalized/beam_stress_resultants.h"
#include "../../math/quadrature.h"
#include "../geometry/line/line2a.h"
#include "../geometry/line/line3a.h"
#include "../geometry/line/line4a.h"

#include <array>
#include <string>
#include <type_traits>
#include <vector>

namespace fem::model {

/**
 * @brief Geometrically exact shear-flexible beam with N nodes.
 *
 * Every node carries `[ux, uy, uz, rx, ry, rz]`, where the rotations form one
 * total global axis-angle vector. The nodes are numbered consecutively along
 * the beam and are equidistant in the natural coordinate.
 *
 * Strains use `N - 1` Gauss points. This rule is exact for the constant-strain
 * states of the interpolation and leaves the transverse shear free of locking.
 * Mass and distributed fields use `N` Gauss points, which integrates the
 * products of two shape functions on a straight equidistant element exactly.
 *
 * Nodal rotations are interpolated relative to one reference node on SO(3), so
 * superposed finite rigid-body motions stay strain free for every N. Initially
 * curved elements are supported for N > 2; the strain of the reference
 * configuration is subtracted.
 *
 * @tparam N Number of beam nodes, 2 to 4.
 */
template<Index N>
struct GEBT : BeamElement<N> {
    static_assert(N >= 2 && N <= 4,
        "GEBT supports two to four nodes");

    static constexpr Index dofs_per_node  = 6;
    static constexpr Index num_dofs       = N * dofs_per_node;
    static constexpr Index num_strains    = 6;

    // Node carrying the frame that nodal rotations are measured against
    static constexpr Index reference_node = (N - 1) / 2;

    // Isoparametric line providing the shape functions
    using LineType = std::conditional_t<N == 2, Line2A, std::conditional_t<N == 3, Line3A, Line4A>>;

    using VecN    = StaticVector<N>;
    using Vec6N   = StaticVector<num_dofs>;
    using Vec9    = StaticVector<9>;
    using Mat9    = StaticMatrix<9, 9>;
    using Mat6N   = StaticMatrix<num_dofs, num_dofs>;
    using Mat3x6N = StaticMatrix<3, num_dofs>;
    using Mat6x6N = StaticMatrix<num_strains, num_dofs>;
    using Mat6x9  = StaticMatrix<num_strains, 9>;
    using Mat9x6N = StaticMatrix<9, num_dofs>;
    using MatN3   = StaticMatrix<N, 3>;

    // Lifecycle and topology
    GEBT(Index elem_id, std::array<Index, N> node_ids_in);
    ElementPtr  copy()              const override;
    std::string type_name()         const override;
    LinePtr     line(Index line_id)       override;

    // Element operators
    Mat6N     stiffness_impl()      override;
    Mat6N     stiffness_geom_impl(
        const Field& target_displacement,
        const Field* target_temperature,
        const Field* base_temperature
    ) override;
    Mat6N     mass_impl()           override;
    MapMatrix evaluate(
        Precision*   tangent,
        Precision*   geometric_tangent,
        NodeData*    internal_force,
        const Field* target_displacement,
        const Field* target_temperature,
        const Field* base_displacement,
        const Field* base_temperature,
        bool         update_state
    ) override;

    // Integration of fields over the reference volume
    Precision     volume() override;
    Precision     integrate_scalar_field (bool scale_by_density, const ScalarField& field) override;
    Vec3          integrate_vector_field (bool scale_by_density, const VecField&    field) override;
    Mat3          integrate_tensor_field (bool scale_by_density, const TenField&    field) override;
    DynamicMatrix integrate_shape_products(bool scale_by_density)                          override;
    void          integrate_vector_field (
        Field&          node_loads,
        bool            scale_by_density,
        const VecField& field
    ) override;

    // Recovery points and their extrapolation to the nodes
    Index            num_ip()                 const override;
    DynamicVector    integration_weights()          override;
    const RowMatrix& extrapolation_matrix()         override;
    RowMatrix        stress_strain_nodal_rst()      override;
    RowMatrix        stress_strain_ip_rst()         override;

    // Result recovery
    void compute_stress_strain(
        FieldView    strain,
        FieldView    stress,
        const Field& target_displacement,
        const Field* target_temperature,
        Precision    zeta,
        const Field* base_displacement,
        const Field* base_temperature
    ) override;
    bool compute_section_forces(
        Field&       section_forces,
        Field&       section_moments,
        const Field& target_displacement,
        const Field* target_temperature,
        const Field* base_displacement = nullptr,
        const Field* base_temperature  = nullptr
    ) override;

private:
    using Strains    = std::vector<BeamGeneralizedStrain<>>;
    using Resultants = std::vector<BeamStressResultants>;

    // Interpolation data at one integration point of the reference configuration
    struct ReferencePoint {
        // Natural coordinate and integration weight w |dX/dr|
        Precision r      = Precision(0);
        Precision weight = Precision(0);

        // Shape functions and their derivatives along the reference arc length
        VecN shape            = VecN::Zero();
        VecN shape_derivative = VecN::Zero();

        // Reference position
        Vec3 position = Vec3::Zero();
    };

    // Nodal section frame D = R(theta) D_ref with derivatives in theta
    struct Frame {
        Mat3                               value;
        std::array<Mat3, 3>                d1;
        std::array<std::array<Mat3, 3>, 3> d2;
    };

    // Rotation of one node relative to the reference node, phi = Log(D_ref^T D)
    struct RelativeRotation {
        Vec3    value       = Vec3::Zero();
        Mat3x6N increment_B = Mat3x6N::Zero(); // body-fixed rotation increment
        Mat3x6N B           = Mat3x6N::Zero(); // increment of the rotation vector
    };

    // Kinematic state of one integration point
    struct PointKinematics {
        ReferencePoint reference;

        // Interpolated relative rotation vector and its arc-length derivative
        Vec3 rotation            = Vec3::Zero();
        Vec3 rotation_derivative = Vec3::Zero();

        // Tangent x' of the shear-point line, global and in the reference-node frame
        Vec3    tangent          = Vec3::Zero();
        Vec3    tangent_local    = Vec3::Zero();
        Mat3x6N tangent_B        = Mat3x6N::Zero();

        // Derivative of [rotation, rotation_derivative, tangent_local]
        Mat9x6N local_B = Mat9x6N::Zero();

        // Strain measure [D^T x', axial(D^T D')] including the reference part
        Vec6    measure = Vec6::Zero();
        Mat6x6N B       = Mat6x6N::Zero();
    };

    struct Kinematics {
        std::array<Frame, N>            frames;
        std::array<RelativeRotation, N> relative;
        std::vector<PointKinematics>    points;
    };

    // Quadrature of the strains and of mass and distributed fields
    static const math::quadrature::Quadrature& strain_scheme();
    static const math::quadrature::Quadrature& volume_scheme();

    // Interpolation in element node order
    static Precision     node_coordinate (Index node);
    std::array<Index, N> line_nodes      ()            const;
    VecN                 shape_function  (Precision r) const;
    VecN                 shape_derivative(Precision r) const;

    // Reference configuration
    MatN3                       node_positions_reference() const;
    Mat3                        reference_frame(Precision r);
    std::vector<ReferencePoint> reference_points(const math::quadrature::Quadrature& scheme) const;
    Precision                   mass_factor(bool scale_by_density);

    // Kinematics
    Vec6N      element_displacement(const Field* displacement) const;
    Kinematics kinematics(const Vec6N& q, bool with_B, bool with_G);
    Strains    strains(const Kinematics& state);

    // Section response
    Mat6                  constitutive_matrix();
    BeamGeneralizedStrain<> thermal_strain     (const ReferencePoint& point, const Field* temperature);
    Resultants            section_resultants (const Kinematics& state, const Field* temperature);
    Vec3                  shear_point_offset ();
    Resultants            continue_resultants(
        const Kinematics& base_state,
        const Resultants& resultants,
        const Vec6N&      delta
    );

    // Tangent contributions
    Mat6N material_tangent (const Kinematics& state);
    Mat6N geometric_tangent(const Kinematics& state, const Resultants& resultants);
};

// Instantiated once in gebt.cpp
extern template struct GEBT<2>;
extern template struct GEBT<3>;
extern template struct GEBT<4>;

} // namespace fem::model
