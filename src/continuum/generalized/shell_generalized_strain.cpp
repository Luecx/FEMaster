#include "shell_generalized_strain.h"

namespace fem::detail {

Mat8 shell_strain_transformation(const Mat2& rotation) {
    const Precision a1  = rotation(0, 0);
    const Precision a2  = rotation(1, 0);
    const Precision b1  = rotation(0, 1);
    const Precision b2  = rotation(1, 1);
    const Precision two = Precision(2);

    // Build the engineering-shear transformation for one symmetric in-plane
    // strain block
    Mat3 plane_strain_transform;
    plane_strain_transform <<
        a1 * a1,       a2 * a2,       a1 * a2,
        b1 * b1,       b2 * b2,       b1 * b2,
        two * a1 * b1, two * a2 * b2, a1 * b2 + a2 * b1;

    const Index membrane_start  = static_cast<Index>(ShellGeneralizedStrain<>::Component::EpsilonXX);
    const Index curvature_start = static_cast<Index>(ShellGeneralizedStrain<>::Component::KappaXX);
    const Index shear_start     = static_cast<Index>(ShellGeneralizedStrain<>::Component::GammaXZ);

    // Apply the same in-plane tensor rotation to membrane strain and curvature,
    // and rotate the transverse shear vector into the target basis
    Mat8 transformation = Mat8::Zero();
    transformation.template block<3, 3>(membrane_start, membrane_start)   = plane_strain_transform;
    transformation.template block<3, 3>(curvature_start, curvature_start) = plane_strain_transform;
    transformation.template block<2, 2>(shear_start, shear_start)         = rotation.transpose();

    return transformation;
}

StaticMatrix<6, 8> shell_strain_thickness_map(Precision z) {
    constexpr Index EXX = static_cast<Index>(ShellGeneralizedStrain<>::Component::EpsilonXX);
    constexpr Index EYY = static_cast<Index>(ShellGeneralizedStrain<>::Component::EpsilonYY);
    constexpr Index GXY = static_cast<Index>(ShellGeneralizedStrain<>::Component::GammaXY);
    constexpr Index KXX = static_cast<Index>(ShellGeneralizedStrain<>::Component::KappaXX);
    constexpr Index KYY = static_cast<Index>(ShellGeneralizedStrain<>::Component::KappaYY);
    constexpr Index KXY = static_cast<Index>(ShellGeneralizedStrain<>::Component::KappaXY);
    constexpr Index GXZ = static_cast<Index>(ShellGeneralizedStrain<>::Component::GammaXZ);
    constexpr Index GYZ = static_cast<Index>(ShellGeneralizedStrain<>::Component::GammaYZ);

    StaticMatrix<6, 8> map = StaticMatrix<6, 8>::Zero();

    // In-plane normal strains: membrane strain plus z times curvature
    map(0, EXX) = Precision(1);
    map(0, KXX) = z;
    map(1, EYY) = Precision(1);
    map(1, KYY) = z;

    // Transverse shear is constant through the thickness
    map(3, GYZ) = Precision(1);
    map(4, GXZ) = Precision(1);

    // In-plane engineering shear: membrane shear plus z times twist
    map(5, GXY) = Precision(1);
    map(5, KXY) = z;

    return map;
}

} // namespace fem::detail
