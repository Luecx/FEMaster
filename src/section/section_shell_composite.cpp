/**
 * @file section_shell_composite.cpp
 * @brief Implements layer-wise through-thickness shell material integration.
 *
 * Every layer is integrated with a composite Simpson rule over its own physical
 * thickness interval. Generalized strains are rotated into the layer axes once
 * per layer; the layer resultants and tangent are rotated back into the
 * geometric shell basis and accumulated.
 *
 * A null output-state pointer denotes a state-neutral constitutive query and is
 * forwarded to every material point without pointer arithmetic.
 *
 * @see CompositeShellSection
 *
 * @author Finn Eggers
 * @date 24.11.2026
 */

#include "section_shell_composite.h"

#include "../continuum/kinematics/deformation_gradient.h"
#include "../continuum/strain/strain_green_lagrange.h"
#include "../continuum/stress/stress_pk2.h"
#include "../core/logging.h"

#include <Eigen/LU>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <utility>
#include <vector>

namespace fem {

/**
 * Constructs a layered shell section.
 *
 * The total thickness is the sum of all layer thicknesses. All layers must
 * share the thermal expansion coefficient and reference temperature because
 * the shell element maps free thermal expansion as a constant membrane strain.
 * All layers must also share one density because shell mass integration uses a
 * constant density through the thickness.
 *
 * @param layers Layers ordered from the bottom to the top shell surface.
 * @param region Element region receiving the section.
 * @param orientation Optional coordinate system defining the section basis.
 * @param csys_axis Zero-based coordinate-system axis projected into the shell plane.
 */
CompositeShellSection::CompositeShellSection(
    std::vector<Layer>         layers,
    model::ElementRegion::Ptr  region,
    cos::CoordinateSystem::Ptr orientation,
    Index                      csys_axis
)
    : ShellSection(
          nullptr,
          std::move(region),
          std::accumulate(layers.begin(), layers.end(), Precision(0),
              [](Precision sum, const Layer& layer) { return sum + layer.thickness; }),
          std::move(orientation),
          csys_axis
      ),
      layers_(std::move(layers)) {
    logging::error(!layers_.empty(),
        "CompositeShellSection: at least one layer is required");

    const auto& reference = layers_.front().material;

    for (const Layer& layer : layers_) {
        logging::error(layer.material && layer.material->has_elasticity(),
            "CompositeShellSection: every layer requires a material with elasticity");
        logging::error(layer.thickness > Precision(0),
            "CompositeShellSection: layer thickness must be positive");
        logging::error(layer.points >= 3 && layer.points % 2 == 1,
            "CompositeShellSection: layer integration points must be odd and at least 3");

        // One common free expansion law for the complete section
        const auto& material = layer.material;
        logging::error(material->has_thermal_expansion() == reference->has_thermal_expansion()
                    && (!material->has_thermal_expansion()
                        || (material->get_thermal_expansion()        == reference->get_thermal_expansion()
                         && material->get_thermal_zero_temperature() == reference->get_thermal_zero_temperature())),
            "CompositeShellSection: all layers must share the same thermal expansion");

        // Mass integration currently assumes one density through the thickness
        logging::error(material->has_density() == reference->has_density()
                    && (!material->has_density()
                        || material->get_density() == reference->get_density()),
            "CompositeShellSection: all layers must share the same density");

        num_mp_ += layer.points;
    }
}

/**
 * Integrates one shell integration point through all layers.
 *
 * Within a layer with `n` points the strain is sampled at equally spaced
 * coordinates `z_k` between its bottom and top surface and weighted with the
 * composite Simpson rule. The layer axes follow from the section axes by an
 * in-plane rotation by the layer angle.
 *
 * Transverse shear uses an energy-consistent laminate correction instead of a
 * constant 5/6. From the zero-strain layer moduli the equilibrium shear-stress
 * distribution of cylindrical bending is integrated in each section direction;
 * equal complementary shear energy gives the factor c relative to int G dz.
 * Shear strains and shear forces are scaled symmetrically by sqrt(c), so the
 * tangent stays symmetric. A homogeneous section yields exactly c = 5/6.
 *
 * @param position_reference Physical reference position of the shell point.
 * @param shell_basis_global Geometric shell basis in global coordinates.
 * @param strain_shell Generalized strain in the geometric shell basis.
 * @param old_material_state First through-thickness input state row.
 * @param new_material_state Optional first through-thickness output state row.
 * @param material_state_stride Scalar distance between consecutive state rows.
 * @param resultants_shell Integrated resultants in the geometric shell basis.
 * @param tangent_shell Consistent generalized tangent in the geometric shell basis.
 */
void CompositeShellSection::evaluate(
    const Vec3&                   position_reference,
    const Mat3&                   shell_basis_global,
    const ShellGeneralizedStrain& strain_shell,
    const Precision*              old_material_state,
    Precision*                    new_material_state,
    Index                         material_state_stride,
    ShellStressResultants&        resultants_shell,
    Mat8&                         tangent_shell
) const {
    // Section axes in shell coordinates. Without an orientation the geometric
    // shell basis is the section basis.
    const Mat3 section_basis_global = orientation_
        ? stress_basis(position_reference, shell_basis_global)
        : shell_basis_global;

    const Mat2 section_axes_in_shell =
        shell_basis_global.template block<3, 2>(0, 0).transpose()
        * section_basis_global.template block<3, 2>(0, 0);

    // Layers integrate the plain transverse shear; the laminate correction is
    // applied afterwards as one symmetric scaling of the shear block
    const Precision shear_correction = Precision(1);
    const Precision degree           = Precision(std::acos(-1.0) / 180.0);

    // Generalized strain and resultant components used by the correction
    constexpr Index EXX = static_cast<Index>(ShellGeneralizedStrain::Component::EpsilonXX);
    constexpr Index EYY = static_cast<Index>(ShellGeneralizedStrain::Component::EpsilonYY);
    constexpr Index GXZ = static_cast<Index>(ShellGeneralizedStrain::Component::GammaXZ);
    constexpr Index GYZ = static_cast<Index>(ShellGeneralizedStrain::Component::GammaYZ);
    constexpr Index NXX = static_cast<Index>(ShellStressResultants::Component::NXX);
    constexpr Index NYY = static_cast<Index>(ShellStressResultants::Component::NYY);
    constexpr Index QX  = static_cast<Index>(ShellStressResultants::Component::QX);
    constexpr Index QY  = static_cast<Index>(ShellStressResultants::Component::QY);

    const Index num_layers = static_cast<Index>(layers_.size());

    // Zero-strain in-plane moduli [Q11, Q22] and transverse shear moduli
    // [G13, G23] of every layer in the section axes
    std::vector<Vec2> modulus_inplane(num_layers);
    std::vector<Vec2> modulus_shear  (num_layers);

    Index first_mp = 0;
    for (Index k = 0; k < num_layers; ++k) {
        const Layer& layer = layers_[k];

        // Layer axes expressed in the section axes
        const Precision c = std::cos(layer.angle * degree);
        const Precision s = std::sin(layer.angle * degree);

        Mat2 layer_rotation;
        layer_rotation << c, -s,
                          s,  c;

        // State-neutral query at zero strain with the history of the middle layer point
        const Precision*          old_state   = old_material_state + (first_mp + layer.points / 2) * material_state_stride;
        const Vec6                zero_voigt  = Vec6::Zero();
        const GreenLagrangeStrain zero_strain = GreenLagrangeStrain(zero_voigt);

        PK2Stress zero_stress;
        Mat6      zero_tangent;

        layer.material->elasticity()->evaluate_plane_stress(
            zero_strain,
            old_state,
            nullptr,
            zero_stress,
            &zero_tangent
        );

        // Generalized tangent per unit thickness at the layer centre, rotated
        // into the section axes: C = T_R(R^T) A(0) D B(0) T_E(R)
        const Mat8 tangent_section = ShellStressResultants::transformation(layer_rotation.transpose())
                                   * ShellStressResultants::thickness_map(Precision(0), Precision(1))
                                   * zero_tangent
                                   * ShellGeneralizedStrain::thickness_map(Precision(0))
                                   * ShellGeneralizedStrain::transformation(layer_rotation);

        modulus_inplane[k] << tangent_section(NXX, EXX), tangent_section(NYY, EYY);
        modulus_shear  [k] << tangent_section(QX , GXZ), tangent_section(QY , GYZ);

        first_mp += layer.points;
    }

    // Energy-consistent shear correction for both section directions alpha.
    // Cylindrical bending about alpha with the in-plane modulus Q(z) has the
    // neutral axis and bending stiffness
    //
    //     z_n = int Q z dz / int Q dz,     D = int Q (z - z_n)^2 dz.
    //
    // Equilibrium of a unit shear force gives the transverse shear stress
    //
    //     tau(z) = F(z) / D,     F(z) = int_{-h/2}^{z} Q (z' - z_n) dz',
    //
    // and equal complementary shear energy defines the section stiffness
    //
    //     1 / S = int tau^2 / G dz.
    //
    // The factor relative to the plain layer sum is c = S / int G dz. A
    // homogeneous section yields exactly c = 5/6, which also remains the
    // fallback for degenerate layups.
    Vec2 correction = Vec2::Constant(Precision(5) / Precision(6));

    for (Index alpha = 0; alpha < 2; ++alpha) {
        // Membrane stiffness, its first moment and the plain shear sum
        Precision sum_Q  = Precision(0);
        Precision sum_Qz = Precision(0);
        Precision sum_G  = Precision(0);
        Precision min_G  = std::numeric_limits<Precision>::infinity();

        Precision z_b = Precision(-0.5) * thickness_;
        for (Index k = 0; k < num_layers; ++k) {
            const Precision z_t = z_b + layers_[k].thickness;
            const Precision Q   = modulus_inplane[k](alpha);
            const Precision G   = modulus_shear  [k](alpha);

            sum_Q  += Q * (z_t - z_b);
            sum_Qz += Q * (z_t * z_t - z_b * z_b) / Precision(2);
            sum_G  += G * (z_t - z_b);
            min_G   = std::min(min_G, G);
            z_b     = z_t;
        }

        if (!(sum_Q > Precision(0)) || !(min_G > Precision(0))) continue;

        const Precision z_n = sum_Qz / sum_Q;

        // Bending stiffness about the neutral axis
        Precision D = Precision(0);

        z_b = Precision(-0.5) * thickness_;
        for (Index k = 0; k < num_layers; ++k) {
            const Precision z_t = z_b + layers_[k].thickness;
            const Precision Q   = modulus_inplane[k](alpha);

            D  += Q * (std::pow(z_t - z_n, 3) - std::pow(z_b - z_n, 3)) / Precision(3);
            z_b = z_t;
        }

        if (!(D > Precision(0))) continue;

        // F is quadratic inside a layer, so three Gauss points per layer
        // integrate the quartic integrand tau^2 / G exactly
        const Precision gauss = std::sqrt(Precision(0.6));
        const Vec3      gauss_points (-gauss            , Precision(0)      , gauss            );
        const Vec3      gauss_weights(Precision(5) / 9, Precision(8) / 9, Precision(5) / 9);

        Precision compliance = Precision(0);
        Precision F_b        = Precision(0);

        z_b = Precision(-0.5) * thickness_;
        for (Index k = 0; k < num_layers; ++k) {
            const Precision z_t  = z_b + layers_[k].thickness;
            const Precision z_m  = Precision(0.5) * (z_b + z_t);
            const Precision half = Precision(0.5) * (z_t - z_b);
            const Precision Q    = modulus_inplane[k](alpha);
            const Precision G    = modulus_shear  [k](alpha);

            // F(z) = F_b + Q/2 ((z - z_n)^2 - (z_b - z_n)^2) inside the layer
            for (Index g = 0; g < 3; ++g) {
                const Precision z   = z_m + half * gauss_points(g);
                const Precision F   = F_b + Q * ((z - z_n) * (z - z_n) - (z_b - z_n) * (z_b - z_n)) / Precision(2);
                const Precision tau = F / D;

                compliance += gauss_weights(g) * half * tau * tau / G;
            }

            // Carry the first moment to the next layer interface
            F_b += Q * ((z_t - z_n) * (z_t - z_n) - (z_b - z_n) * (z_b - z_n)) / Precision(2);
            z_b  = z_t;
        }

        const Precision factor = Precision(1) / (compliance * sum_G);
        if (std::isfinite(factor) && factor > Precision(0)) correction(alpha) = factor;
    }

    // Symmetric scaling of the shear block in the geometric shell basis. With
    // M = P diag(sqrt(c)) P^T the shear strain entering the layers and the
    // integrated shear forces are both scaled by M, so the tangent stays
    // symmetric and Q_alpha = c_alpha int G dz gamma_alpha in section axes.
    const Vec2 correction_root = correction.cwiseSqrt();
    const Mat2 shear_scaling   = section_axes_in_shell
                               * correction_root.asDiagonal()
                               * section_axes_in_shell.transpose();

    Mat8 generalized_scaling = Mat8::Identity();
    generalized_scaling.template block<2, 2>(GXZ, GXZ) = shear_scaling;

    const ShellGeneralizedStrain strain_corrected(generalized_scaling * strain_shell.values());

    resultants_shell.values().setZero();
    tangent_shell.setZero();

    Precision z_bottom = Precision(-0.5) * thickness_;
    Index     mp       = 0;

    for (const Layer& layer : layers_) {
        // Rotate the section axes about the normal into the layer axes.
        const Precision c = std::cos(layer.angle * degree);
        const Precision s = std::sin(layer.angle * degree);

        Mat2 layer_rotation;
        layer_rotation << c, -s,
                          s,  c;

        const Mat2 layer_axes_in_shell     = section_axes_in_shell * layer_rotation;
        const Mat8 strain_shell_to_layer   = ShellGeneralizedStrain::transformation(layer_axes_in_shell);
        const Mat8 resultants_layer_to_shell =
            ShellStressResultants::transformation(layer_axes_in_shell.transpose());

        const ShellGeneralizedStrain strain_layer(strain_shell_to_layer * strain_corrected.values());

        ShellStressResultants resultants_layer;
        Mat8                  tangent_layer;

        resultants_layer.values().setZero();
        tangent_layer.setZero();

        const Precision dz = layer.thickness / Precision(layer.points - 1);

        for (Index point = 0; point < layer.points; ++point, ++mp) {
            // Composite Simpson weights 1, 4, 2, ..., 4, 1 times dz/3
            const Precision z       = z_bottom + Precision(point) * dz;
            const bool      end     = point == 0 || point == layer.points - 1;
            const Precision simpson = end ? Precision(1) : (point % 2 == 1 ? Precision(4) : Precision(2));
            const Precision w       = simpson * dz / Precision(3);

            // Reconstruct the material-point strain in the layer axes; E_zz
            // follows from the plane-stress reduction.
            const GreenLagrangeStrain material_strain = strain_layer.at_thickness(z);

            const Precision* old_state = old_material_state + mp * material_state_stride;
            Precision* new_state = new_material_state
                ? new_material_state + mp * material_state_stride
                : nullptr;

            PK2Stress material_stress;
            Mat6      material_tangent;

            layer.material->elasticity()->evaluate_plane_stress(
                material_strain,
                old_state,
                new_state,
                material_stress,
                &material_tangent
            );

            // Integrate membrane forces, bending moments and corrected shear forces
            resultants_layer.accumulate(material_stress, z, w, shear_correction);

            // dR/dE_gen += w A(z) D B(z)
            tangent_layer.noalias() += w
                * ShellStressResultants::thickness_map(z, shear_correction)
                * material_tangent
                * ShellGeneralizedStrain::thickness_map(z);
        }

        // Rotate the layer contribution back into the geometric shell basis.
        resultants_shell.values() += resultants_layer_to_shell * resultants_layer.values();
        tangent_shell.noalias()   += resultants_layer_to_shell * tangent_layer * strain_shell_to_layer;

        z_bottom += layer.thickness;
    }

    // Scale the integrated shear forces and the shear rows and columns of the tangent
    resultants_shell.values() = generalized_scaling * resultants_shell.values();
    tangent_shell             = generalized_scaling * tangent_shell * generalized_scaling;
}

/**
 * Recovers physical Cauchy stress in the layer containing z.
 *
 * The material is evaluated at the Green-Lagrange base strain in the layer axes
 * using the history of the nearest stored layer point. The PK2-to-Cauchy
 * push-forward is differentiated with respect to both Delta S and Delta F, as
 * for the homogeneous integrated section.
 */
CauchyStress CompositeShellSection::recover_stress(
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
    // Locate the layer containing z. Interface points belong to the lower
    // layer; points outside the section are clamped to the outer layers.
    Index     layer_index = static_cast<Index>(layers_.size()) - 1;
    Index     first_mp    = 0;
    Precision z_bottom    = Precision(-0.5) * thickness_;

    for (Index i = 0; i + 1 < static_cast<Index>(layers_.size()); ++i) {
        if (z <= z_bottom + layers_[i].thickness) {
            layer_index = i;
            break;
        }
        z_bottom += layers_[i].thickness;
        first_mp += layers_[i].points;
    }

    const Layer& layer = layers_[layer_index];

    // Use the history of the nearest stored point of the layer.
    const Precision dz        = layer.thickness / Precision(layer.points - 1);
    const Precision position  = std::clamp((z - z_bottom) / dz, Precision(0), Precision(layer.points - 1));
    const Index     state_mp  = first_mp + std::lround(position);
    const Precision* old_state = old_material_state + state_mp * material_state_stride;

    const Mat3 output_basis_global  = stress_basis(position_reference, shell_basis_global);
    const Mat3 section_basis_global = orientation_ ? output_basis_global : shell_basis_global;

    const Precision degree = Precision(std::acos(-1.0) / 180.0);
    const Precision c      = std::cos(layer.angle * degree);
    const Precision s      = std::sin(layer.angle * degree);

    Mat3 layer_rotation = Mat3::Identity();
    layer_rotation(0, 0) =  c;
    layer_rotation(0, 1) = -s;
    layer_rotation(1, 0) =  s;
    layer_rotation(1, 1) =  c;

    const Mat3 layer_basis_global = section_basis_global * layer_rotation;

    const Mat2 layer_axes_in_shell =
        shell_basis_global.template block<3, 2>(0, 0).transpose()
        * layer_basis_global.template block<3, 2>(0, 0);

    const ShellGeneralizedStrain base_layer      = strain_base.transformed(layer_axes_in_shell);
    const ShellGeneralizedStrain increment_layer = strain_increment.transformed(layer_axes_in_shell);

    // Reconstruct base and increment material strain at the recovery thickness
    const GreenLagrangeStrain material_strain_base      = base_layer.at_thickness(z);
    const GreenLagrangeStrain material_strain_increment = increment_layer.at_thickness(z);

    PK2Stress stress_base;
    Mat6      material_tangent;

    layer.material->elasticity()->evaluate_plane_stress(material_strain_base, old_state, nullptr, stress_base, &material_tangent);

    // Linear stress increment; the zero zz column ignores the unprescribed E_zz
    const PK2Stress stress_increment(Vec6(material_tangent * material_strain_increment.voigt()));

    // Express both PK2 stresses from the layer axes in the global basis,
    // S_global = Q S Q^T, with the layer basis Q (section axes rotated by the
    // ply angle) holding the local axes as columns
    const PK2Stress stress_base_global      = stress_base.transformed(layer_basis_global, Mat3::Identity());
    const PK2Stress stress_increment_global = stress_increment.transformed(layer_basis_global, Mat3::Identity());

    const DeformationGradient deformation_base(deformation_gradient_base);
    const Precision           J0 = deformation_base.jacobian();
    logging::error(J0 > Precision(0) && std::isfinite(J0),
        "CompositeShellSection: invalid base deformation gradient during stress linearization, J = ", J0);

    // First-order continuation of sigma = J^-1 F S F^T about (F0, S0):
    // sigma = sigma(F0, S0) + d sigma(dF, dS)
    const Mat3 sigma = stress_base_global.to_cauchy(deformation_base).tensor()
                     + stress_base_global.cauchy_increment(deformation_base,
                                                           deformation_gradient_increment,
                                                           stress_increment_global).tensor();

    return CauchyStress(sigma).transformed(Mat3::Identity(), output_basis_global);
}

material::Material::Ptr CompositeShellSection::material_at(Index mp) const {
    Index first_mp = 0;
    for (const Layer& layer : layers_) {
        if (mp < first_mp + layer.points) {
            return layer.material;
        }
        first_mp += layer.points;
    }

    logging::error(false,
        "CompositeShellSection: material point ", mp, " exceeds the ", num_mp_, " section points");
    return nullptr;
}

Index CompositeShellSection::material_state_size() const {
    Index maximum_size = 0;
    for (const Layer& layer : layers_) {
        maximum_size = std::max(maximum_size, layer.material->elasticity()->state_size());
    }
    return maximum_size;
}

/**
 * Returns the thickness-averaged density of all layers.
 *
 * The constructor currently enforces equal layer densities, so the mean is the
 * common density. The weighted form is kept for a later extension to layer-wise
 * mass integration.
 *
 * @return Mean density, or -1 if any layer has no density.
 */
Precision CompositeShellSection::density() const {
    Precision mass = Precision(0);
    for (const Layer& layer : layers_) {
        if (!layer.material->has_density()) {
            return Precision(-1);
        }
        mass += layer.material->get_density() * layer.thickness;
    }
    return mass / thickness_;
}

void CompositeShellSection::info() {
    ShellSection::info();
    logging::info(true, "   Layers     : ", layers_.size());
    for (const Layer& layer : layers_) {
        logging::info(true, "      ", layer.material->name,
                            ", t=", layer.thickness,
                            ", angle=", layer.angle,
                            ", points=", layer.points,
                            layer.name.empty() ? "" : ", name=", layer.name);
    }
}

// Copies the section for one compiled instance; the copy keeps the section id
Section::Ptr CompositeShellSection::instantiate(model::ElementRegion::Ptr region,
                                                const Mat3&               rotation,
                                                const Vec3&               translation) const {
    auto copy          = std::make_shared<CompositeShellSection>(*this);
    copy->region_      = std::move(region);
    copy->orientation_ = orientation_ ? orientation_->transformed(rotation, translation) : nullptr;
    return copy;
}

} // namespace fem
