/**
 * @file deformation_gradient.h
 * @brief Declares the typed deformation gradient F = dx/dX.
 *
 * The deformation gradient is the central kinematic quantity of the continuum
 * library. It maps reference line elements dX onto current line elements
 * dx = F dX and is the only object through which stresses and strains are
 * pushed forward or pulled back between configurations. The same type is used
 * for the total gradient F, for the factors Fe and Fp of a multiplicative split
 * F = Fe Fp, and for the stretch tensors U and V of the polar decomposition.
 *
 * F is a general, non-symmetric second-order tensor and is therefore stored as a
 * full three-by-three matrix. Derived metrics and strain measures are obtained
 * through the conversion members declared here.
 *
 * With Order >= 1 the gradient carries derivatives with respect to N inputs. The
 * derivative rows use the column-major components vec(F).
 *
 * @see deformation_gradient.inl
 * @see cauchy_green_right.h
 * @see cauchy_green_left.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#pragma once

#include "../quantity.h"
#include "../quantity_fwd.h"

namespace fem::continuum {

/**
 * @brief General deformation gradient F mapping reference to current line elements.
 *
 * Default construction gives the identity, i.e. the undeformed state. The type
 * owns no history and performs no admissibility checks on construction; callers
 * that require det(F) > 0 validate it where the gradient is formed, because only
 * they can report the element or material point at which it failed.
 *
 * @tparam N Number of independent inputs of the derivatives.
 * @tparam Order Highest stored derivative: 0 value, 1 gradient, 2 Hessians.
 */
template<int N, int Order>
struct DeformationGradient : Quantity<9, N, Order, Mat3> {
    using Base = Quantity<9, N, Order, Mat3>;

    // Constructs the identity deformation gradient of the undeformed state
    DeformationGradient();

    // Constructs from the full, generally non-symmetric tensor F
    explicit DeformationGradient(const Mat3& tensor);

    // Interpolates F = I + sum_a u_a (dN_a/dX)^T. The inputs are the nodal
    // translations ordered as [u_1, u_2, ...] with three entries per node.
    template<int Nodes>
    DeformationGradient(const StaticVector<3 * Nodes>& displacements,
                        const StaticMatrix<Nodes, 3>&  dNdX) requires(N == 3 * Nodes);

    // Returns the stored tensor F. Mutable access would invalidate stored
    // derivatives and is limited to the value-only form.
    [[nodiscard]] const Mat3& tensor() const;
    [[nodiscard]] Mat3&       tensor() requires(Order == 0);

    // Returns the volume ratio J = det(F)
    [[nodiscard]] Precision jacobian() const;

    // Returns the inverse F^-1, which maps current back to reference line elements
    [[nodiscard]] Mat3 inverse() const;

    // Returns the material metric C = F^T F
    [[nodiscard]] RightCauchyGreen<N, Order> right_cauchy_green() const;

    // Returns the spatial metric b = F F^T
    [[nodiscard]] LeftCauchyGreen<N, Order> left_cauchy_green() const;

    // Returns E = 0.5 * (F^T F - I) in the reference basis
    [[nodiscard]] GreenLagrangeStrain<N, Order> green_lagrange() const;

    // Returns the directional derivative dE = sym(F^T dF) for an increment dF
    [[nodiscard]] GreenLagrangeStrain<N, Order> green_lagrange_increment(const Mat3& increment) const requires(Order == 0);

    // Returns the material logarithmic strain H = 0.5 * ln(F^T F)
    [[nodiscard]] HenckyStrain<N, Order> hencky() const requires(N == 0 && Order == 0);

    // Multiplicative split F = Fe Fp; the supplied factor must be invertible
    [[nodiscard]] DeformationGradient elastic_part(const DeformationGradient<>& Fp) const requires(Order == 0);
    [[nodiscard]] DeformationGradient plastic_part(const DeformationGradient<>& Fe) const requires(Order == 0);

private:
    // Chains the derivatives of scale * F^T F or scale * F F^T with those of F
    template<bool Right, class Result>
    void differentiate_metric(Result& out, Precision scale) const;
};

} // namespace fem::continuum

#include "deformation_gradient.inl"
