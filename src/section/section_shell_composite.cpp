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
#include "../material/lamina_elasticity.h"

#include <Eigen/LU>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <utility>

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
 * @brief Returns the in-plane rotation from the section axes to the layer axes.
 *
 * The ply angle theta is measured in degrees about the shell normal from the
 * first section axis. The layer axes in section coordinates are the columns of
 *
 *     R_ply = [ cos theta  -sin theta ]
 *             [ sin theta   cos theta ].
 *
 * Appended to the section rotation, R_section * R_ply holds the layer axes in
 * geometric shell coordinates.
 *
 * @return Layer axes in section coordinates.
 */
Mat2 CompositeShellSection::Layer::rotation() const {
    // Ply angle in radians
    const Precision theta = angle * Precision(std::acos(-1.0) / 180.0);
    const Precision c     = std::cos(theta);
    const Precision s     = std::sin(theta);

    Mat2 result;
    result << c, -s,
              s,  c;
    return result;
}

/**
 * @brief Returns the distance between neighboring layer points.
 *
 * The points are spaced equally from the bottom to the top layer surface, so
 * the first and last point lie on the layer interfaces,
 *
 *     dz = t / (n - 1).
 *
 * @return Point spacing dz in thickness direction.
 */
Precision CompositeShellSection::Layer::spacing() const {
    return thickness / Precision(points - 1);
}

/**
 * @brief Returns the composite Simpson weight of one layer point.
 *
 * For an odd number of equidistant points the composite Simpson rule uses
 *
 *     w_k = dz / 3 * (1, 4, 2, 4, ..., 2, 4, 1)_k.
 *
 * The weights sum to the layer thickness and integrate cubic profiles exactly.
 *
 * @param point Zero-based point index within the layer, bottom to top.
 * @return Integration weight of the point.
 */
Precision CompositeShellSection::Layer::weight(Index point) const {
    // End points weigh 1, odd interior points 4 and even interior points 2
    const bool      end     = point == 0 || point == points - 1;
    const Precision simpson = end ? Precision(1) : (point % 2 == 1 ? Precision(4) : Precision(2));

    return simpson * spacing() / Precision(3);
}

/**
 * Integrates one shell integration point through all layers.
 *
 * Within a layer with `n` points the strain is sampled at equally spaced
 * coordinates `z_k` between its bottom and top surface and weighted with the
 * composite Simpson rule. The layer axes follow from the section axes by an
 * in-plane rotation by the layer angle.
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
    // Rotation from the geometric shell axes into the section axes
    const Mat2 shell_to_section = section_rotation(position_reference, shell_basis_global);

    const Precision shear_correction = Precision(5) / Precision(6);

    resultants_shell.values().setZero();
    tangent_shell.setZero();

    Precision z_bottom = Precision(-0.5) * thickness_;
    Index     mp       = 0;

    for (const Layer& layer : layers_) {
        // Rotate the section axes about the normal into the layer axes.
        const Mat2 layer_axes_in_shell     = shell_to_section * layer.rotation();
        const Mat8 strain_shell_to_layer   = ShellGeneralizedStrain::transformation(layer_axes_in_shell);
        const Mat8 resultants_layer_to_shell =
            ShellStressResultants::transformation(layer_axes_in_shell.transpose());

        const ShellGeneralizedStrain strain_layer(strain_shell_to_layer * strain_shell.values());

        ShellStressResultants resultants_layer;
        Mat8                  tangent_layer;

        resultants_layer.values().setZero();
        tangent_layer.setZero();

        for (Index point = 0; point < layer.points; ++point, ++mp) {
            // Equidistant layer point with its composite Simpson weight
            const Precision z = z_bottom + Precision(point) * layer.spacing();
            const Precision w = layer.weight(point);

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
    const Precision dz        = layer.spacing();
    const Precision position  = std::clamp((z - z_bottom) / dz, Precision(0), Precision(layer.points - 1));
    const Index     state_mp  = first_mp + std::lround(position);
    const Precision* old_state = old_material_state + state_mp * material_state_stride;

    const Mat3 output_basis_global  = stress_basis(position_reference, shell_basis_global);
    const Mat3 section_basis_global = orientation_ ? output_basis_global : shell_basis_global;

    // Ply rotation about the shell normal
    Mat3 layer_rotation = Mat3::Identity();
    layer_rotation.template block<2, 2>(0, 0) = layer.rotation();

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

/**
 * Recovers the current normal shell thickness at one shell integration point.
 *
 * Each layer rotates the mechanical generalized strain into its layer axes and
 * integrates the current normal stretch lambda_n(z) over its reference
 * thickness with the composite Simpson rule of evaluate(). Every layer point
 * solves the plane-stress condition with its committed history. The free
 * thermal expansion is common to all layers and enters every normal stretch.
 *
 * LAMINA layers carry only a synthetic, uncoupled thickness stiffness. Their
 * mechanical thickness strain is not identified by the material data, so these
 * layers keep their reference thickness, scaled by the free thermal stretch
 * sqrt(1 + 2 eps_th).
 *
 * @param position_reference    Physical reference position of the shell point.
 * @param shell_basis_global    Geometric shell basis in global coordinates.
 * @param strain_shell          Mechanical generalized strain in the geometric shell basis.
 * @param thermal_strain        Isotropic free thermal strain alpha * (T - T0).
 * @param old_material_state    First committed through-thickness state row.
 * @param material_state_stride Scalar distance between consecutive state rows.
 * @return Current normal shell thickness.
 */
Precision CompositeShellSection::current_thickness(
    const Vec3&                   position_reference,
    const Mat3&                   shell_basis_global,
    const ShellGeneralizedStrain& strain_shell,
    Precision                     thermal_strain,
    const Precision*              old_material_state,
    Index                         material_state_stride
) const {
    // Rotation from the geometric shell axes into the section axes, as in evaluate()
    const Mat2 shell_to_section = section_rotation(position_reference, shell_basis_global);

    // Free normal stretch of the isotropic thermal expansion
    const Precision thermal_stretch = std::sqrt(Precision(1) + Precision(2) * thermal_strain);

    Precision thickness = Precision(0);
    Precision z_bottom  = Precision(-0.5) * thickness_;
    Index     mp        = 0;

    for (const Layer& layer : layers_) {
        const auto& elasticity = *layer.material->elasticity();

        // LAMINA layers keep their reference thickness up to thermal expansion
        if (elasticity.as<material::LaminaElasticity>()) {
            thickness += thermal_stretch * layer.thickness;
            z_bottom  += layer.thickness;
            mp        += layer.points;
            continue;
        }

        // Rotate the mechanical strain about the normal into the layer axes
        const ShellGeneralizedStrain strain_layer = strain_shell.transformed(shell_to_section * layer.rotation());

        for (Index point = 0; point < layer.points; ++point, ++mp) {
            // Equidistant layer point with its composite Simpson weight
            const Precision z = z_bottom + Precision(point) * layer.spacing();
            const Precision w = layer.weight(point);

            const Precision* old_state = old_material_state + mp * material_state_stride;

            thickness += w * normal_stretch(elasticity, strain_layer.at_thickness(z), thermal_strain, old_state);
        }

        z_bottom += layer.thickness;
    }

    return thickness;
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
