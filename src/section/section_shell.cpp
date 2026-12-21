/**
 * @file section_shell.cpp
 * @brief Implements common shell section construction and output-basis handling.
 *
 * The abstract base class contains no constitutive shell law. This translation
 * unit implements validation, physical-stress basis construction, thickness
 * recovery support and diagnostic output shared by every concrete section.
 *
 * @see ShellSection
 *
 * @author Finn Eggers
 * @date 22.07.2026
 */

#include "section_shell.h"

#include "../continuum/kinematics/cauchy_green_right.h"
#include "../continuum/strain/strain_green_lagrange.h"
#include "../continuum/stress/stress_pk2.h"
#include "../core/logging.h"

#include <Eigen/Geometry>

#include <cmath>

#include <sstream>
#include <utility>

namespace fem {

/**
 * Initializes the properties shared by every shell-section formulation.
 *
 * Thickness is a physical integration measure and must be positive. The
 * selected coordinate-system axis arrives in the internal zero-based convention
 * and must identify one of the three orientation axes. Material and element-
 * region associations are transferred to the generic `Section` base.
 *
 * @param material Material associated with the section formulation.
 * @param region Element region receiving the section.
 * @param thickness Positive physical shell thickness.
 * @param orientation Optional spatial coordinate system for material and output axes.
 * @param csys_axis Zero-based orientation axis projected into the shell plane.
 */
ShellSection::ShellSection(
    material::Material::Ptr    material,
    model::ElementRegion::Ptr  region,
    Precision                  thickness,
    cos::CoordinateSystem::Ptr orientation,
    Index                      csys_axis
)
    : thickness_  (thickness),
      orientation_(std::move(orientation)),
      csys_axis_  (csys_axis) {
    // A non-positive thickness invalidates constitutive integration, mass
    // integration and every physical thickness-coordinate mapping.
    logging::error(thickness_ > Precision(0),
        "ShellSection: thickness must be positive");

    // The external one-based CSYSAXIS value has already been converted to this
    // zero-based index before construction.
    logging::error(csys_axis_ >= 0 && csys_axis_ < 3,
        "ShellSection: CSYSAXIS must be 1, 2 or 3");

    // Store the associations inherited from the generic Section base class.
    material_ = std::move(material);
    region_   = std::move(region);
}

/**
 * Constructs the physical-stress output basis at one shell point.
 *
 * Without an explicit orientation, physical stresses remain global Cartesian
 * components and the identity basis is returned. Otherwise, the selected
 * coordinate-system axis is evaluated at the physical reference point,
 * projected into the shell tangent plane and normalized. Crossing the shell
 * normal with that direction completes a right-handed orthonormal basis.
 *
 * A selected axis that is locally parallel to the shell normal is rejected. An
 * explicit material/output orientation is never replaced by a fallback axis.
 *
 * @param position_reference Physical reference position of the shell point.
 * @param shell_basis_global Orthonormal geometric shell basis in global coordinates.
 * @return Physical-stress component basis expressed in global coordinates.
 */
Mat3 ShellSection::stress_basis(
    const Vec3& position_reference,
    const Mat3& shell_basis_global
) const {
    // Without a user orientation, physical stresses are ordinary global tensor
    // components and therefore require no local basis construction.
    if (!orientation_) {
        return Mat3::Identity();
    }

    const Precision projection_tolerance = Precision(1e-6);

    // Normalize defensively so the projection tolerance has a clear geometric
    // meaning independent of small numerical basis errors.
    const Vec3 normal = shell_basis_global.col(2).normalized();

    // Evaluate the material orientation at the reference position.
    const Mat3 orientation_axes = orientation_->basis(position_reference);
    const Vec3 source_axis      = orientation_axes.col(csys_axis_);

    // Remove the normal component of the selected axis:
    //
    //     e1_raw = a - (a . n) n.
    Vec3 stress_e1 = source_axis - normal * source_axis.dot(normal);

    // An explicitly selected axis must be valid everywhere on the section. A
    // silent fallback would make the requested material/output orientation
    // ineffective and is therefore forbidden.
    logging::error(stress_e1.norm() > projection_tolerance,
        "ShellSection: CSYSAXIS ", csys_axis_ + 1,
        " is perpendicular to the shell surface and cannot define the stress basis");

    stress_e1.normalize();

    // Complete the right-handed orthonormal basis with the shell normal.
    const Vec3 stress_e2 = normal.cross(stress_e1).normalized();

    Mat3 basis;
    basis.col(0) = stress_e1;
    basis.col(1) = stress_e2;
    basis.col(2) = normal;

    return basis;
}

/**
 * @brief Returns the in-plane rotation from the geometric shell axes to the section axes.
 *
 * Every shell element supplies its strain in the orthonormal geometric shell
 * basis Q_shell = [g1, g2, n], which follows the element parametrization and
 * therefore differs from element to element. Material laws, prescribed ABD
 * matrices and layer angles are defined in the section basis
 * Q_section = [s1, s2, n] instead. Both bases share the shell normal n, so they
 * differ only by a rotation about n.
 *
 * The rotation is expressed by the in-plane blocks of both bases,
 *
 *     R = Q_shell[:, 0:2]^T Q_section[:, 0:2],    R_ij = g_i . s_j.
 *
 * Column j of R holds the section axis s_j in shell coordinates. Passed to
 * ShellGeneralizedStrain::transformation(R) or transformed(R), it maps
 * generalized strain components from shell into section axes; R^T maps
 * resultants and tangents back. Since both blocks are orthonormal and share
 * the normal, R is a proper 2x2 rotation, R^T R = I and det R = 1.
 *
 * Without an orientation the section basis is the shell basis itself and R is
 * the identity. stress_basis() is not used in that case, because it returns
 * the global Cartesian basis for stress output, not the shell basis.
 *
 * Composite sections append the ply rotation on the right, R * R_ply, to reach
 * the axes of an individual layer.
 *
 * @param position_reference Physical reference position of the shell point.
 * @param shell_basis_global Orthonormal geometric shell basis in global coordinates.
 * @return In-plane rotation R from shell to section axes.
 */
Mat2 ShellSection::section_rotation(
    const Vec3& position_reference,
    const Mat3& shell_basis_global
) const {
    // Without an orientation the section axes are the geometric shell axes
    if (!orientation_) {
        return Mat2::Identity();
    }

    // Projected orientation axes completed with the shell normal
    const Mat3 section_basis_global = stress_basis(position_reference, shell_basis_global);

    // R_ij = g_i . s_j from the in-plane blocks of both bases
    return shell_basis_global.template block<3, 2>(0, 0).transpose()
         * section_basis_global.template block<3, 2>(0, 0);
}

void ShellSection::info() {
    // All concrete sections share these model associations and orientation data.
    logging::info(true, "ShellSection:");
    logging::info(true, "   Material   : ", (material_    ? material_    ->name : "-"));
    logging::info(true, "   Region     : ", (region_      ? region_      ->name : "-"));
    logging::info(true, "   Orientation: ", (orientation_ ? orientation_->name : "-"));
    logging::info(orientation_ != nullptr, "   CSYSAXIS   : ", csys_axis_ + 1);
    logging::info(true, "   Thickness  : ", thickness_);
}

std::string ShellSection::str() const {
    std::ostringstream os;

    // Keep the compact representation stable for logs and model summaries.
    os << "ShellSection: t=" << thickness_
       << ", material="      << (material_    ? material_    ->name : std::string("-"))
       << ", orientation="   << (orientation_ ? orientation_->name : std::string("-"))
       << ", csysaxis="      << (orientation_ ? std::to_string(csys_axis_ + 1) : std::string("-"))
       << ", region="        << (region_      ? region_      ->name : std::string("-"))
       << " ("               << (region_      ? region_->size() : 0) << ")";

    return os.str();
}

/**
 * @brief Returns the thermally expanded reference thickness as the current shell thickness.
 *
 * Sections without a through-thickness material law, such as the ABD section,
 * provide no mechanical thickness strain. Only the isotropic free thermal
 * expansion changes their thickness. With the thermal Green-Lagrange strain
 * E_th = eps_th I, the free normal stretch is
 *
 *     lambda_th = sqrt(1 + 2 eps_th).
 *
 * @param position_reference    Physical reference position of the shell point.
 * @param shell_basis_global    Geometric shell basis in global coordinates.
 * @param strain_shell          Mechanical generalized strain in the geometric shell basis.
 * @param thermal_strain        Isotropic free thermal strain alpha * (T - T0).
 * @param old_material_state    First committed through-thickness state row.
 * @param material_state_stride Scalar distance between consecutive state rows.
 * @return Thermally expanded reference shell thickness.
 */
Precision ShellSection::current_thickness(
    const Vec3&                   position_reference,
    const Mat3&                   shell_basis_global,
    const ShellGeneralizedStrain& strain_shell,
    Precision                     thermal_strain,
    const Precision*              old_material_state,
    Index                         material_state_stride
) const {
    (void) position_reference;
    (void) shell_basis_global;
    (void) strain_shell;
    (void) old_material_state;
    (void) material_state_stride;

    // Free normal stretch of the isotropic thermal expansion
    return thickness_ * std::sqrt(Precision(1) + Precision(2) * thermal_strain);
}

/**
 * @brief Returns the current stretch of the shell normal at one material point.
 *
 * The thickness strain E_zz is not prescribed by the shell kinematics. It
 * follows from the plane-stress condition S33 = 0, which the elasticity solves
 * with the committed history and without writing any state. With the converged
 * right Cauchy-Green tensor C = I + 2 E, the deformed normal of the reference
 * surface direction N = e3 is n = F^-T N / |F^-T N|. The current distance
 * between neighboring deformed surfaces per unit reference thickness is then
 *
 *     lambda_n = 1 / |F^-T N| = 1 / sqrt(N . C^-1 N) = 1 / sqrt((C^-1)_33).
 *
 * Unlike the fibre stretch sqrt(C33), this measure excludes the tilt caused by
 * transverse shear and equals the normal thickness of the deformed layer.
 *
 * The material law only sees the mechanical strain. Shell elements remove the
 * isotropic free thermal strain eps_th I additively from the Green-Lagrange
 * strain, so the total strain that defines the metric is
 *
 *     E = E_mech + eps_th I,
 *
 * which includes the free thermal expansion of the thickness. A freely
 * expanding point with E_mech = 0 thus yields lambda_n = sqrt(1 + 2 eps_th).
 *
 * @param elasticity     Elastic law of the material point.
 * @param strain         Mechanical Green-Lagrange strain in material axes; E_zz is a start value.
 * @param thermal_strain Isotropic free thermal strain alpha * (T - T0).
 * @param old_state      Committed material-point history row.
 * @return Current normal stretch lambda_n.
 */
Precision ShellSection::normal_stretch(
    const material::Elasticity& elasticity,
    const GreenLagrangeStrain&  strain,
    Precision                   thermal_strain,
    const Precision*            old_state
) {
    // Solve S33 = 0 for the mechanical thickness strain without writing history
    PK2Stress                 stress;
    const GreenLagrangeStrain solved = elasticity.evaluate_plane_stress(strain, old_state, nullptr, stress);

    // Total strain with the isotropic free thermal expansion
    const GreenLagrangeStrain total(Mat3(solved.tensor() + thermal_strain * Mat3::Identity()));

    // Normal component of the inverse metric, (C^-1)_33 = N . C^-1 N
    const Precision inverse_normal = total.right_cauchy_green().inverse()(2, 2);

    logging::error(inverse_normal > Precision(0) && std::isfinite(inverse_normal),
        "ShellSection: invalid metric during thickness recovery");

    // Distance stretch between neighboring deformed surfaces
    return Precision(1) / std::sqrt(inverse_normal);
}

} // namespace fem
