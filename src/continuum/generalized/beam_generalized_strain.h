/**
 * @file beam_generalized_strain.h
 * @brief Declares the generalized section strain of a shear-flexible beam.
 *
 * A geometrically exact (Simo-Reissner) beam describes the deformation of its
 * cross-section by two vectors in the local section frame d_1, d_2, d_3:
 *
 *     Gamma = D^T x' - e_1     translational strain [epsilon, gamma_2, gamma_3]
 *     K     = axial(D^T D')    rotational strain    [kappa_1, kappa_2, kappa_3]
 *
 * with the director frame D = [d_1, d_2, d_3] and the centerline x along the
 * arc length. epsilon is the axial strain, gamma_2 and gamma_3 the transverse
 * shear strains, kappa_1 the torsional twist rate and kappa_2, kappa_3 the
 * bending curvatures. Both vectors vanish for rigid-body motions.
 *
 * The six components are work-conjugate to `BeamStressResultants`.
 *
 * @see beam_generalized_strain.inl
 * @see beam_stress_resultants.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#pragma once

#include "../quantity.h"
#include "../quantity_fwd.h"

namespace fem::continuum {

/**
 * @brief Six-component section strain of a shear-flexible beam.
 *
 * Components are expressed in the local section frame. Default construction
 * gives the undeformed state. The type also stores increments or variations of
 * the section strain; callers distinguish these roles.
 *
 * @tparam N Number of independent inputs of the derivatives.
 * @tparam Order Highest stored derivative: 0 value, 1 gradient, 2 Hessians.
 */
template<int N, int Order>
struct BeamGeneralizedStrain : Quantity<6, N, Order> {
    using Base = Quantity<6, N, Order>;

    // Component order of the internal six-entry vector
    enum class Component : Index {
        Epsilon = 0,
        Gamma2  = 1,
        Gamma3  = 2,
        Kappa1  = 3,
        Kappa2  = 4,
        Kappa3  = 5
    };

    // Constructs a zero section strain
    BeamGeneralizedStrain();

    // Constructs the state in the order defined by Component
    explicit BeamGeneralizedStrain(const Vec6& values);

    // Constructs from the translational strain Gamma and the rotational strain K
    BeamGeneralizedStrain(const Vec3& translational,
                          const Vec3& rotational);

    // Returns a named component. Mutable access is limited to the value-only form
    Precision& operator[](Component component) requires(Order == 0);
    Precision  operator[](Component component) const;

    // Returns the translational strain [epsilon, gamma_2, gamma_3]
    [[nodiscard]] Vec3        translational() const;

    // Returns the rotational strain [kappa_1, kappa_2, kappa_3]
    [[nodiscard]] Vec3        rotational()    const;

    // Returns all components by constant or mutable access
    [[nodiscard]] const Vec6& values()        const;
    [[nodiscard]] Vec6&       values() requires(Order == 0);
};

} // namespace fem::continuum

#include "beam_generalized_strain.inl"
