/**
 * @file section_shell.cpp
 * @brief Implements common shell section construction and output-basis handling.
 *
 * The abstract base class contains no constitutive shell law. This translation
 * unit implements validation, physical-stress basis construction and
 * diagnostic output shared by every concrete section.
 *
 * @see ShellSection
 *
 * @author Finn Eggers
 * @date 22.07.2026
 */

#include "section_shell.h"

#include "../core/logging.h"
#include "../material/elasticity.h"
#include "../material/strain/shell_material_strain.h"

#include <Eigen/Geometry>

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

    // Curvilinear coordinate systems depend on position. Convert the physical
    // reference point first and then evaluate the local coordinate-system axes.
    const Vec3 point_local      = orientation_->to_local(position_reference);
    const Mat3 orientation_axes = orientation_->get_axes(point_local);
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

Precision ShellSection::normal_stretch(const ShellGeneralizedStrain& strain,
                                       Precision                     z,
                                       const material::Elasticity&   elasticity,
                                       const Precision*              old_state) {
    using G = ShellGeneralizedStrain::Component;

    ShellMaterialStrain material_strain;
    material_strain.values() << strain[G::EpsilonXX] + z * strain[G::KappaXX],
                                strain[G::EpsilonYY] + z * strain[G::KappaYY],
                                strain[G::GammaXY]   + z * strain[G::KappaXY],
                                strain[G::GammaXZ],
                                strain[G::GammaYZ];

    const auto&     e   = material_strain.values();
    const Precision e33 = elasticity.shell_thickness_strain(material_strain, old_state);

    Mat2 metric;
    metric << Precision(1) + Precision(2) * e(0), e(2),
              e(2),                               Precision(1) + Precision(2) * e(1);
    const Vec2 shear(e(3), e(4));

    logging::error(metric(0, 0) > Precision(0) && metric.determinant() > Precision(0),
        "Shell thickness recovery: invalid in-plane metric");

    const Precision normal_squared = Precision(1) + Precision(2) * e33
                                   - shear.dot(metric.inverse() * shear);

    logging::error(normal_squared > Precision(0),
        "Shell thickness recovery: non-positive normal stretch");

    return std::sqrt(normal_squared);
}

} // namespace fem
