/**
 * @file b33.h
 * @brief Defines the two-node three-dimensional Euler-Bernoulli beam element.
 *
 * The beam subsystem uses B33 for linear elastic stiffness, consistent mass,
 * initial-stress geometric stiffness and element-nodal stress/strain recovery.
 * Common section frames and reference-state validation belong to BeamElement.
 * A corotational finite-rotation elastic formulation supplies the residual and
 * its consistent tangent, while retaining the classical reference mass.
 *
 * @see B33
 * @see BeamElement
 */

#pragma once

#include "beam.h"
#include "../geometry/line/line2a.h"

#include <limits>

namespace fem {
namespace model {

/**
 * @brief Two-node three-dimensional Euler-Bernoulli beam element.
 *
 * The element provides the linear elastic beam stiffness, consistent mass and
 * the classical initial-stress geometric stiffness used by linear buckling.
 * Prestress is derived directly from the supplied nodal displacement field;
 * no integration-point force/stress scratch field is required.
 *
 * The corotational formulation removes rigid-body motion, uses Euler-Bernoulli
 * bending in the rotating chord frame and retains the distinct centroid,
 * shear point and reference point of the section.
 */
struct B33 : BeamElement<2> {
    B33(Index elem_id, std::array<Index, 2> node_ids_in)
        : BeamElement(elem_id, node_ids_in) {}

    // Instance expansion copies only persistent element topology. Sections,
    // dense ids and runtime state are assigned by Model::compile() afterwards.
    ElementPtr copy() const override { return std::make_shared<B33>(elem_id, node_ids); }

    std::string type_name() const override { return "B33"; }

    StaticMatrix<12, 12> stiffness_impl() override {
        const StaticMatrix<12, 12> Trot = transformation();
        StaticMatrix<12, 12> K_sp = StaticMatrix<12, 12>::Zero();

        Precision E   = get_elasticity()->youngs;
        Precision G   = get_elasticity()->shear;
        Precision A   = get_profile()->area_;
        Precision Iy  = get_profile()->inertia_y_;
        Precision Iz  = get_profile()->inertia_z_;
        Precision Iyz = get_profile()->product_inertia_yz_;
        Precision It  = get_profile()->torsion_inertia_;
        Precision L   = length();

        Precision phi = Precision(0);
        const Precision scale = std::max<Precision>(Precision(1), std::abs(Iy) + std::abs(Iz));
        if (std::abs(Iyz) > scale * Precision(1e-14)) {
            phi = principal_angle();
            const Precision cph = std::cos(phi);
            const Precision sph = std::sin(phi);
            const Precision c2 = cph * cph;
            const Precision s2 = sph * sph;
            const Precision sc = sph * cph;
            const Precision Iy_p = Iy * c2 + Iz * s2 - 2 * Iyz * sc;
            const Precision Iz_p = Iy * s2 + Iz * c2 + 2 * Iyz * sc;
            Iy = Iy_p;
            Iz = Iz_p;
        }

        const Precision a = E * A / L;
        const Precision b = G * It / L;
        const Precision c = E * Iz / (L * L * L);
        const Precision d = E * Iy / (L * L * L);
        const Precision M = L * L;

        K_sp <<
            a,         0,         0,        0,         0,         0,       -a,         0,         0,        0,         0,         0,
            0,    12 * c,         0,        0,         0, 6 * c * L,        0,   -12 * c,         0,        0,         0, 6 * c * L,
            0,         0,    12 * d,        0,-6 * d * L,         0,        0,         0,   -12 * d,        0,-6 * d * L,         0,
            0,         0,         0,        b,         0,         0,        0,         0,         0,       -b,         0,         0,
            0,         0,-6 * d * L,        0, 4 * d * M,         0,        0,         0, 6 * d * L,        0, 2 * d * M,         0,
            0, 6 * c * L,         0,        0,         0, 4 * c * M,        0,-6 * c * L,         0,        0,         0, 2 * c * M,
           -a,         0,         0,        0,         0,         0,        a,         0,         0,        0,         0,         0,
            0,   -12 * c,         0,        0,         0,-6 * c * L,        0,    12 * c,         0,        0,         0,-6 * c * L,
            0,         0,   -12 * d,        0, 6 * d * L,         0,        0,         0,    12 * d,        0, 6 * d * L,         0,
            0,         0,         0,       -b,         0,         0,        0,         0,         0,        b,         0,         0,
            0,         0,-6 * d * L,        0, 2 * d * M,         0,        0,         0, 6 * d * L,        0, 4 * d * M,         0,
            0, 6 * c * L,         0,        0,         0, 2 * c * M,        0,-6 * c * L,         0,        0,         0, 4 * c * M;

        Profile* pr = get_profile();
        Precision ey   = pr->offset_y_;
        Precision ez   = pr->offset_z_;
        Precision refy = pr->reference_y_;
        Precision refz = pr->reference_z_;

        BeamElement<2>::rotate_yz_to_principal(phi, ey, ez);
        BeamElement<2>::rotate_yz_to_principal(phi, refy, refz);

        // Only bending and torsion follow the shear-point line. Axial
        // extension belongs to the centroid and must not acquire fictitious
        // extension/bending coupling from the shear-center offset.
        StaticMatrix<12, 12> K_axial = StaticMatrix<12, 12>::Zero();
        K_axial(0, 0) = a;
        K_axial(0, 6) = -a;
        K_axial(6, 0) = -a;
        K_axial(6, 6) = a;
        K_sp(0, 0) = 0;
        K_sp(0, 6) = 0;
        K_sp(6, 0) = 0;
        K_sp(6, 6) = 0;

        const StaticMatrix<12, 12> B_smp_to_sp = BeamElement<2>::rigid_offset_N(ey, ez);
        const StaticMatrix<12, 12> K_smp =
            B_smp_to_sp.transpose() * K_sp * B_smp_to_sp + K_axial;
        const StaticMatrix<12, 12> B_ref_to_smp = BeamElement<2>::rigid_offset_N(-refy, -refz);
        const StaticMatrix<12, 12> K_ref = B_ref_to_smp.transpose() * K_smp * B_ref_to_smp;
        return Trot.transpose() * K_ref * Trot;
    }

    StaticMatrix<12, 12> mass_impl() override {
        const StaticMatrix<12, 12> Trot = transformation();
        StaticMatrix<12, 12> M_smp = StaticMatrix<12, 12>::Zero();

        Precision A   = get_profile()->area_;
        Precision L   = length();
        Precision rho = get_material()->get_density();
        Precision Ip  = get_profile()->inertia_y_ + get_profile()->inertia_z_;
        Precision IpA = Ip / A;

        M_smp <<
            140,        0,         0,         0,         0,         0,        70,         0,         0,         0,          0,          0,
              0,      156,         0,         0,         0,    22 * L,         0,        54,         0,         0,          0,    -13 * L,
              0,        0,       156,         0,   -22 * L,         0,         0,         0,        54,         0,     13 * L,          0,
              0,        0,         0, 140 * IpA,         0,         0,         0,         0,         0,  70 * IpA,          0,          0,
              0,        0,   -22 * L,         0, 4 * L * L,         0,         0,         0,   -13 * L,         0, -3 * L * L,          0,
              0,   22 * L,         0,         0,         0, 4 * L * L,         0,    13 * L,         0,         0,          0, -3 * L * L,
             70,        0,         0,         0,         0,         0,       140,         0,         0,         0,          0,          0,
              0,       54,         0,         0,         0,    13 * L,         0,       156,         0,         0,          0,    -22 * L,
              0,        0,        54,         0,   -13 * L,         0,         0,         0,       156,         0,     22 * L,          0,
              0,        0,         0,  70 * IpA,         0,         0,         0,         0,         0, 140 * IpA,          0,          0,
              0,        0,    13 * L,         0,-3 * L * L,         0,         0,         0,    22 * L,         0,  4 * L * L,          0,
              0,  -13 * L,         0,         0,         0,-3 * L * L,         0,   -22 * L,         0,         0,          0,  4 * L * L;

        M_smp *= rho * L * A / 420;

        Precision phi = Precision(0);
        {
            const Precision Iy  = get_profile()->inertia_y_;
            const Precision Iz  = get_profile()->inertia_z_;
            const Precision Iyz = get_profile()->product_inertia_yz_;
            const Precision scale = std::max<Precision>(Precision(1), std::abs(Iy) + std::abs(Iz));
            if (std::abs(Iyz) > scale * Precision(1e-14)) phi = principal_angle();
        }

        Profile* pr = get_profile();
        Precision refy = pr->reference_y_;
        Precision refz = pr->reference_z_;

        BeamElement<2>::rotate_yz_to_principal(phi, refy, refz);

        // Mass properties are centroidal: moving the shear point must not
        // move the center of mass or introduce a fictitious rotary inertia.
        const StaticMatrix<12, 12> B_ref_to_smp = BeamElement<2>::rigid_offset_N(-refy, -refz);
        const StaticMatrix<12, 12> M_ref = B_ref_to_smp.transpose() * M_smp * B_ref_to_smp;
        return Trot.transpose() * M_ref * Trot;
    }

    // Two recovery IPs at the element ends; they do not enter the stiffness
    Index num_ip() const override { return 2; }

    RowMatrix stress_strain_nodal_rst() override {
        RowMatrix rst = RowMatrix::Zero(2, 3);
        rst(0, 0) = Precision(-1);
        rst(1, 0) = Precision( 1);
        return rst;
    }
    RowMatrix stress_strain_ip_rst()    override { return stress_strain_nodal_rst(); }

    // Recovery IPs coincide with the nodes; equal weights per end
    const RowMatrix& extrapolation_matrix() override {
        static const RowMatrix matrix = RowMatrix::Identity(2, 2);
        return matrix;
    }
    DynamicVector    integration_weights()  override { return DynamicVector::Ones(2); }

    using Vec12 = StaticVector<12>;
    using Mat12 = StaticMatrix<12, 12>;

    MapMatrix evaluate(
        Precision* tangent, Precision* geometric_tangent, NodeData* internal_force,
        const Field* target_displacement, const Field* target_temperature,
        const Field* base_displacement, const Field* base_temperature,
        bool update_state
    ) override;

    void compute_stress_strain(
        FieldView strain, FieldView stress, const Field& target_displacement,
        const Field* target_temperature, Precision zeta,
        const Field* base_displacement, const Field* base_temperature
    ) override;

    bool compute_section_forces(
        Field& section_forces, Field& section_moments,
        const Field& target_displacement, const Field* target_temperature,
        const Field* base_displacement = nullptr,
        const Field* base_temperature = nullptr
    ) override;

    Mat12 stiffness_geom_impl(
        const Field& target_displacement, const Field* target_temperature,
        const Field* base_temperature
    ) override;

private:
    // Six basic deformational coordinates:
    // centroid extension, twist, end bending angles y0/y1 and z0/z1.
    struct BasicState {
        Vec6 d = Vec6::Zero();
        StaticMatrix<6, 12> B = StaticMatrix<6, 12>::Zero();
        std::array<Mat12, 6> H;
    };
    struct MechanicalState {
        Vec12 force = Vec12::Zero();
        Mat12 tangent = Mat12::Zero();
        Mat12 geometric_increment = Mat12::Zero();
    };

    Vec12 element_displacement(const Field* field) const;
    Mat3 reference_section_frame(bool principal);
    BasicState basic_state(const Vec12& q);
    StaticMatrix<6, 6> basic_stiffness();
    Precision thermal_extension(const Field* temperature);
    MechanicalState linearized_state(
        const Vec12& q0, const Vec12& q,
        const Field* base_temperature, const Field* target_temperature,
        bool with_tangent, bool with_force, bool with_geometric
    );

public:
    LinePtr line(Index line_id) override {
        (void) line_id;
        return std::make_shared<Line2A>(this->node_ids);
    }
};

} // namespace model
} // namespace fem
