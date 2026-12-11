/**
 * @file beam_stress_resultants.h
 * @brief Declares the section force and moment resultants of a beam.
 *
 * The resultants are the force n and moment m transmitted by a cross-section,
 * expressed in the local section frame:
 *
 *     n = [N, V_2, V_3]    axial force and shear forces
 *     m = [T, M_2, M_3]    torque and bending moments
 *
 * They are work-conjugate to `BeamGeneralizedStrain`: the internal virtual
 * work per unit length is n . dGamma + m . dK. Moments depend on the point they
 * are taken about; `shifted()` moves them between section points.
 *
 * @see beam_stress_resultants.cpp
 * @see beam_generalized_strain.h
 *
 * @author Finn Eggers
 * @date 11.12.2026
 */

#pragma once

#include "../../core/types_eig.h"
#include "../../core/types_num.h"

namespace fem {

/**
 * @brief Six section resultants of a beam in the local section frame.
 *
 * Default construction gives zero resultants. The type also stores resultant
 * increments; callers distinguish these roles.
 */
struct BeamStressResultants {
    // Component order of the internal six-entry vector
    enum class Component : Index {
        N  = 0,
        V2 = 1,
        V3 = 2,
        T  = 3,
        M2 = 4,
        M3 = 5
    };

    // Constructs zero resultants
    BeamStressResultants() = default;

    // Constructs the resultants in the order defined by Component
    explicit BeamStressResultants(const Vec6& values);

    // Constructs from the section force n and the section moment m
    BeamStressResultants(const Vec3& forces,
                         const Vec3& moments);

    // Returns a named component by mutable or constant access
    Precision& operator[](Component component);
    Precision  operator[](Component component) const;

    // Returns the section force [N, V_2, V_3]
    [[nodiscard]] Vec3                 forces()                     const;

    // Returns the section moment [T, M_2, M_3]
    [[nodiscard]] Vec3                 moments()                    const;

    // Moves the moment reference point, m' = m + lever x n
    [[nodiscard]] BeamStressResultants shifted(const Vec3& lever)   const;

    // Returns all components by constant or mutable access
    [[nodiscard]] const Vec6&          values()                     const;
    [[nodiscard]] Vec6&                values();

private:
    // [N, V_2, V_3, T, M_2, M_3]
    Vec6 values_{Vec6::Zero()};
};

} // namespace fem
