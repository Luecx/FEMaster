/**
 * @file shell_generalized_strain.h
 * @brief Declares membrane, curvature and transverse-shear strains for shells.
 *
 * The eight-component state combines three membrane strains, three curvatures
 * and two transverse shear strains. Shell elements pass this state to a
 * `ShellSection`, which returns stress resultants and the section tangent.
 *
 * At a thickness coordinate z the state reconstructs the material-point
 * Green-Lagrange strain
 *
 *     E_xx = eps_xx + z kappa_xx,  E_yy = eps_yy + z kappa_yy,
 *     2E_xy = gamma_xy + z kappa_xy,  2E_xz = gamma_xz,  2E_yz = gamma_yz.
 *
 * The thickness-normal component E_zz is not part of shell kinematics; it is
 * left at zero and determined by the plane-stress reduction of the material.
 *
 * @see shell_generalized_strain.inl
 */

#pragma once

#include "../quantity.h"
#include "../quantity_fwd.h"

namespace fem::continuum {

/**
 * @brief Generalized strain state of a Reissner-Mindlin shell section.
 *
 * Holds the membrane strains eps, curvatures kappa and transverse shear
 * strains gamma of the reference surface in the local shell basis, with
 * engineering shear in both in-plane tensors. The state is produced by shell
 * element kinematics and consumed by `ShellSection`, which returns the
 * work-conjugate `ShellStressResultants`.
 *
 * Integrated sections reconstruct the material-point strain through the
 * thickness with `at_thickness()`; `thickness_map()` provides the same linear
 * map for the section tangent. The type also stores increments or variations.
 *
 * @tparam N Number of independent inputs of the derivatives.
 * @tparam Order Highest stored derivative: 0 value, 1 gradient, 2 Hessians.
 */
template<int N, int Order>
struct ShellGeneralizedStrain : Quantity<8, N, Order> {
    using Base = Quantity<8, N, Order>;

    // Component order used by the internal eight-entry vector
    enum class Component : Index {
        EpsilonXX = 0,
        EpsilonYY = 1,
        GammaXY   = 2,
        KappaXX   = 3,
        KappaYY   = 4,
        KappaXY   = 5,
        GammaXZ   = 6,
        GammaYZ   = 7
    };

    // Constructs a zero generalized shell strain
    ShellGeneralizedStrain();

    // Constructs the state in the order defined by Component
    explicit ShellGeneralizedStrain(const Vec8& values);

    // Maps natural strain components linearly onto local physical components,
    // for example after a tying interpolation in natural coordinates
    template<int K, class Derived>
    ShellGeneralizedStrain(const Quantity<K, N, Order>&      natural,
                           const Eigen::MatrixBase<Derived>& map);

    // Returns a named component. Mutable access is limited to the value-only form
    Precision& operator[](Component component) requires(Order == 0);
    Precision  operator[](Component component) const;

    // Returns the membrane strain block [epsilon_xx, epsilon_yy, gamma_xy]
    [[nodiscard]] Vec3 membrane() const;

    // Returns the curvature block [kappa_xx, kappa_yy, kappa_xy]
    [[nodiscard]] Vec3 curvature() const;

    // Returns the transverse-shear block [gamma_xz, gamma_yz]
    [[nodiscard]] Vec2 transverse_shear() const;

    // In-plane basis transformations for membrane strain, curvature and
    // transverse-shear components. The columns of the rotation matrix contain
    // the target in-plane basis vectors expressed in the current basis.
    [[nodiscard]] ShellGeneralizedStrain transformed(const Mat2& rotation) const;
    [[nodiscard]] static Mat8            transformation(const Mat2& rotation);

    // Reconstructs the material-point Green-Lagrange strain at thickness coordinate z
    [[nodiscard]] GreenLagrangeStrain<N, Order> at_thickness(Precision z) const;

    // Linear map from generalized components to material Voigt strain at z
    [[nodiscard]] static StaticMatrix<6, 8> thickness_map(Precision z);

    // Returns all generalized components by constant or mutable access
    [[nodiscard]] const Vec8& values() const;
    [[nodiscard]] Vec8&       values() requires(Order == 0);
};

} // namespace fem::continuum

#include "shell_generalized_strain.inl"
