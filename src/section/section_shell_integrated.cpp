/**
 * @file section_shell_integrated.cpp
 * @brief Implements explicit through-thickness shell material integration.
 *
 * Generalized membrane strains, curvatures and transverse-shear strains are
 * reconstructed at five Simpson points. The material model returns stress and,
 * for generalized section assembly, a five-component consistent tangent at every
 * point. These quantities are integrated directly into generalized resultants
 * and an eight-component section tangent.
 *
 * A null output-state pointer denotes a state-neutral constitutive query. The
 * integrated section propagates that null target through every through-thickness
 * material point without performing pointer arithmetic on it. Stress-recovery
 * calls also pass a null tangent pointer because no material derivative is needed
 * for output conversion.
 *
 * @see IntegratedShellSection
 *
 * @author Finn Eggers
 * @date 22.07.2026
 */

#include "section_shell_integrated.h"

#include "../continuum/kinematics/deformation_gradient.h"
#include "../continuum/strain/strain_green_lagrange.h"
#include "../continuum/stress/stress_pk2.h"
#include "../core/logging.h"

#include <Eigen/LU>

#include <array>
#include <cmath>
#include <utility>

namespace fem {
namespace {

// Composite Simpson coordinates on the normalized thickness interval [-1,1]
constexpr std::array<Precision, 5> simpson_points {
    Precision(-1),
    Precision(-0.5),
    Precision(0),
    Precision(0.5),
    Precision(1)
};

// Composite Simpson weights on [-1,1]. Multiplication by h/2 maps the rule to
// the physical interval [-h/2,h/2].
constexpr std::array<Precision, 5> simpson_weights {
    Precision(1) / Precision(6),
    Precision(4) / Precision(6),
    Precision(2) / Precision(6),
    Precision(4) / Precision(6),
    Precision(1) / Precision(6)
};

} // namespace

/**
 * Constructs a five-point through-thickness integrated shell section.
 *
 * The base class validates thickness and orientation data. Constitutive support
 * for the requested strain measure is checked at evaluation time because the
 * owning material may provide only selected shell formulations.
 *
 * @param material Material evaluated at every through-thickness point.
 * @param region Element region receiving the section.
 * @param thickness Positive physical shell thickness.
 * @param orientation Optional coordinate system defining the material basis.
 * @param csys_axis Zero-based coordinate-system axis projected into the shell plane.
 */
IntegratedShellSection::IntegratedShellSection(
    material::Material::Ptr    material,
    model::ElementRegion::Ptr  region,
    Precision                  thickness,
    cos::CoordinateSystem::Ptr orientation,
    Index                      csys_axis
)
    : ShellSection(
          std::move(material),
          std::move(region),
          thickness,
          std::move(orientation),
          csys_axis
      ) {}

/**
 * Integrates one shell integration point through the five physical material
 * points of the section.
 *
 * The state pointers address the first old/new material-point rows belonging to
 * the shell integration point. Consecutive rows are separated by
 * `material_state_stride` scalar components. `new_material_state == nullptr`
 * marks a state-neutral query and is forwarded as `nullptr` to every material
 * point instead of creating or advancing through-thickness trial history.
 *
 * Generalized membrane strains and curvatures reconstruct the in-plane material
 * strain through
 *
 *     epsilon(z) = epsilon_0 + z kappa,
 *
 * while transverse shear is constant through the thickness. Each material point
 * returns stress and an explicitly requested five-component material tangent.
 * Simpson integration then assembles membrane forces, bending moments,
 * transverse shear forces and the consistent generalized tangent. Oriented
 * quantities are transformed back into the geometric shell basis used by the
 * element.
 *
 * @param position_reference Physical reference position of the shell point.
 * @param shell_basis_global Geometric shell basis in global coordinates.
 * @param strain_shell Generalized strain in the geometric shell basis.
 * @param old_material_state First of the five through-thickness input state rows.
 * @param new_material_state Optional first through-thickness output state row.
 * @param material_state_stride Scalar distance between consecutive state rows.
 * @param resultants_shell Integrated resultants in the geometric shell basis.
 * @param tangent_shell Consistent generalized tangent in the geometric shell basis.
 */
void IntegratedShellSection::evaluate(
    const Vec3&                   position_reference,
    const Mat3&                   shell_basis_global,
    const ShellGeneralizedStrain& strain_shell,
    const Precision*              old_material_state,
    Precision*                    new_material_state,
    Index                         material_state_stride,
    ShellStressResultants&        resultants_shell,
    Mat8&                         tangent_shell
) const {
    // Validate the material and exact shell strain measure before constructing
    // any through-thickness constitutive state.
    logging::error(material_ && material_->has_elasticity(),
        "IntegratedShellSection requires a material with elasticity");
    // Determine the material section basis. Without a prescribed orientation the
    // geometric shell basis itself is the material basis.
    const Mat3 section_basis_global = orientation_
        ? stress_basis(position_reference, shell_basis_global)
        : shell_basis_global;

    const Mat2 section_axes_in_shell =
        shell_basis_global.template block<3, 2>(0, 0).transpose()
        * section_basis_global.template block<3, 2>(0, 0);

    // Transform generalized shell strain into material-section coordinates once
    // before integrating through the thickness.
    const Mat8 strain_shell_to_section =
        ShellGeneralizedStrain::transformation(section_axes_in_shell);
    const ShellGeneralizedStrain strain_section(
        strain_shell_to_section * strain_shell.values()
    );

    const Precision shear_correction = Precision(5) / Precision(6);

    ShellStressResultants resultants_section;
    Mat8                  tangent_section;

    resultants_section.values().setZero();
    tangent_section.setZero();

    // Integrate all five physical material points through the shell thickness.
    for (Index mp = 0; mp < 5; ++mp) {
        const Precision z = Precision(0.5) * thickness_ * simpson_points[mp];
        const Precision w = Precision(0.5) * thickness_ * simpson_weights[mp];

        // Reconstruct the material-point strain at the current thickness
        // coordinate; E_zz follows from the plane-stress reduction.
        const GreenLagrangeStrain material_strain = strain_section.at_thickness(z);

        // Resolve the material-point history rows without advancing a null output
        // pointer during state-neutral evaluations.
        const Precision* old_state = old_material_state + mp * material_state_stride;
        Precision* new_state = new_material_state
            ? new_material_state + mp * material_state_stride
            : nullptr;

        PK2Stress material_stress;
        Mat6      material_tangent;

        // The section is always evaluated at an exact Green-Lagrange base state.
        // Linear continuation away from that state is handled by the shell element.
        material_->elasticity()->evaluate_plane_stress(
            material_strain,
            old_state,
            new_state,
            material_stress,
            &material_tangent
        );

        // Integrate membrane forces, bending moments and corrected shear forces
        resultants_section.accumulate(material_stress, z, w, shear_correction);

        // Integrate the complete consistent generalized tangent contribution:
        //
        //     dR/dE_gen += w A(z) D B(z),
        //
        // with B(z) mapping generalized to material strain and A(z) mapping
        // material stress back to resultants.
        tangent_section.noalias() += w
            * ShellStressResultants::thickness_map(z, shear_correction)
            * material_tangent
            * ShellGeneralizedStrain::thickness_map(z);
    }

    // Without material orientation, section and shell bases are identical and no
    // result transformation is necessary.
    if (!orientation_) {
        resultants_shell = resultants_section;
        tangent_shell    = tangent_section;
        return;
    }

    // Transform integrated resultants and tangent back into geometric shell axes.
    const Mat2 shell_axes_in_section = section_axes_in_shell.transpose();
    const Mat8 resultants_section_to_shell =
        ShellStressResultants::transformation(shell_axes_in_section);

    resultants_shell = ShellStressResultants(
        resultants_section_to_shell * resultants_section.values()
    );

    tangent_shell =
        resultants_section_to_shell
        * tangent_section
        * strain_shell_to_section;
}

/**
 * Recovers physical Cauchy stress from an exact finite-strain shell material
 * base state followed by one affine perturbation.
 *
 * The material is evaluated once at the Green-Lagrange base strain to obtain
 * S0 and the consistent reduced tangent C0. The mechanical strain increment
 * produces Delta S = C0 Delta E. The PK2-to-Cauchy push-forward is then
 * differentiated with respect to both Delta S and Delta F.
 */
CauchyStress IntegratedShellSection::recover_stress(
    const Vec3&                   position_reference,
    const Mat3&                   shell_basis_global,
    const ShellGeneralizedStrain& strain_base,
    const ShellGeneralizedStrain& strain_increment,
    const Precision*              old_material_state,
    Index                         material_state_stride,
    Precision                     z,
    const Mat3&                   deformation_gradient_base,
    const Mat3&                   deformation_gradient_increment
) const {
    logging::error(material_ && material_->has_elasticity(),
        "IntegratedShellSection requires a material with elasticity");

    const auto elasticity = material_->elasticity();
    const Mat3 output_basis_global   = stress_basis(position_reference, shell_basis_global);
    const Mat3 recovery_basis_global = orientation_ ? output_basis_global : shell_basis_global;

    const Mat2 recovery_axes_in_shell =
        shell_basis_global.template block<3, 2>(0, 0).transpose()
        * recovery_basis_global.template block<3, 2>(0, 0);

    const ShellGeneralizedStrain base_material      = strain_base.transformed(recovery_axes_in_shell);
    const ShellGeneralizedStrain increment_material = strain_increment.transformed(recovery_axes_in_shell);

    // Reconstruct base and increment material strain at the recovery thickness
    const GreenLagrangeStrain material_strain_base      = base_material.at_thickness(z);
    const GreenLagrangeStrain material_strain_increment = increment_material.at_thickness(z);

    Index state_mp = 0;
    Precision state_distance = std::abs(z - Precision(0.5) * thickness_ * simpson_points[0]);

    for (Index mp = 1; mp < 5; ++mp) {
        const Precision z_mp     = Precision(0.5) * thickness_ * simpson_points[mp];
        const Precision distance = std::abs(z - z_mp);
        if (distance < state_distance) {
            state_mp       = mp;
            state_distance = distance;
        }
    }

    const Precision* old_state = old_material_state + state_mp * material_state_stride;

    PK2Stress stress_base;
    Mat6      material_tangent;

    elasticity->evaluate_plane_stress(material_strain_base, old_state, nullptr, stress_base, &material_tangent);

    // Linear stress increment; the zero zz column ignores the unprescribed E_zz
    const PK2Stress stress_increment(Vec6(material_tangent * material_strain_increment.voigt()));

    // Express both local PK2 stresses in the global basis, S_global = Q S Q^T,
    // with the recovery basis Q holding the local axes as columns
    const PK2Stress stress_base_global      = stress_base.transformed(recovery_basis_global, Mat3::Identity());
    const PK2Stress stress_increment_global = stress_increment.transformed(recovery_basis_global, Mat3::Identity());

    const DeformationGradient deformation_base(deformation_gradient_base);
    const Precision           J0 = deformation_base.jacobian();
    logging::error(J0 > Precision(0) && std::isfinite(J0),
        "IntegratedShellSection: invalid base deformation gradient during stress linearization, J = ", J0);

    // First-order continuation of sigma = J^-1 F S F^T about (F0, S0):
    // sigma = sigma(F0, S0) + d sigma(dF, dS)
    const Mat3 sigma = stress_base_global.to_cauchy(deformation_base).tensor()
                     + stress_base_global.cauchy_increment(deformation_base,
                                                           deformation_gradient_increment,
                                                           stress_increment_global).tensor();

    return CauchyStress(sigma).transformed(Mat3::Identity(), output_basis_global);
}

/**
 * Recovers the current normal shell thickness at one shell integration point.
 *
 * The mechanical generalized strain is rotated into the material section basis
 * and reconstructed at the five Simpson points of evaluate(). Each point solves
 * the plane-stress condition with its committed history and returns its current
 * normal stretch lambda_n(z). The current thickness is the integral over the
 * reference thickness,
 *
 *     h = int_{-h0/2}^{h0/2} lambda_n(z) dz,
 *
 * evaluated with the same composite Simpson rule.
 *
 * @param position_reference    Physical reference position of the shell point.
 * @param shell_basis_global    Geometric shell basis in global coordinates.
 * @param strain_shell          Mechanical generalized strain in the geometric shell basis.
 * @param old_material_state    First of the five committed through-thickness state rows.
 * @param material_state_stride Scalar distance between consecutive state rows.
 * @return Current normal shell thickness.
 */
Precision IntegratedShellSection::current_thickness(
    const Vec3&                   position_reference,
    const Mat3&                   shell_basis_global,
    const ShellGeneralizedStrain& strain_shell,
    const Precision*              old_material_state,
    Index                         material_state_stride
) const {
    logging::error(material_ && material_->has_elasticity(),
        "IntegratedShellSection requires a material with elasticity");

    // Material section axes in shell coordinates, as used by evaluate()
    const Mat3 section_basis_global = orientation_
        ? stress_basis(position_reference, shell_basis_global)
        : shell_basis_global;

    const Mat2 section_axes_in_shell =
        shell_basis_global.template block<3, 2>(0, 0).transpose()
        * section_basis_global.template block<3, 2>(0, 0);

    const ShellGeneralizedStrain strain_section = strain_shell.transformed(section_axes_in_shell);

    // Integrate the normal stretch over the reference thickness
    Precision thickness = Precision(0);

    for (Index mp = 0; mp < 5; ++mp) {
        const Precision z = Precision(0.5) * thickness_ * simpson_points[mp];
        const Precision w = Precision(0.5) * thickness_ * simpson_weights[mp];

        const Precision* old_state = old_material_state + mp * material_state_stride;

        thickness += w * normal_stretch(*material_->elasticity(), strain_section.at_thickness(z), old_state);
    }

    return thickness;
}

// Copies the section for one compiled instance; the copy keeps the section id
Section::Ptr IntegratedShellSection::instantiate(model::ElementRegion::Ptr region,
                                                 const Mat3&               rotation,
                                                 const Vec3&               translation) const {
    auto copy          = std::make_shared<IntegratedShellSection>(*this);
    copy->region_      = std::move(region);
    copy->orientation_ = orientation_ ? orientation_->transformed(rotation, translation) : nullptr;
    return copy;
}

} // namespace fem
