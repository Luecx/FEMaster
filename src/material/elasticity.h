/**
 * @file elasticity.h
 * @brief Declares the common interface for elastic constitutive models.
 *
 * `Elasticity` separates element and section kinematics from constitutive
 * evaluation. Callers select the overload matching their strain measure and
 * dimensional reduction; implementations return the work-conjugate stress and,
 * when requested, the symmetric material tangent in the same basis.
 *
 * Every evaluation receives separate input and output state rows for the current
 * material point. The input row is always valid and remains unchanged, while a
 * history-dependent implementation writes its updated history to the output
 * row. Ownership and commitment of these rows belong to the nonlinear state
 * manager rather than to the constitutive model.
 *
 * Tangents are optional throughout the interface. A null tangent pointer means
 * that the caller requests only stress and constitutive state. Implementations
 * must therefore avoid constructing a tangent when the pointer is null unless
 * an internal reduction algorithm itself requires a local derivative.
 *
 * @see material::Material
 * @see loadcase::tools::NonlinearStateManager
 *
 * @author Finn Eggers
 * @date 07.08.2026
 */

#pragma once

#include "../core/castable.h"
#include "../core/core.h"

#include <memory>
#include <vector>

namespace fem {

struct GreenLagrangeStrain;
struct PK2Stress;

namespace material {

/**
 * @brief Polymorphic interface for solid, shell and truss elasticity.
 *
 * Every constitutive evaluation uses three-dimensional Green-Lagrange strain
 * with work-conjugate second Piola-Kirchhoff stress. Solids call `evaluate()`
 * directly. Shells and trusses call `evaluate_plane_stress()` and
 * `evaluate_uniaxial_stress()`, which reduce the same three-dimensional
 * response by static condensation of the unconstrained strain components before
 * symmetrization. A
 * model therefore only has to implement `evaluate_exact()` to support all element
 * families; models that are only defined in a reduced state, such as a lamina,
 * override the corresponding reduction instead.
 *
 * Strain arguments must be total constitutive states. Linearized callers
 * evaluate the base state and apply the returned dS/dE to increments.
 *
 * Castable provides mutable and const runtime access to concrete implementations.
 *
 * Material-point state is passed as non-owning input/output storage.
 * `state_size()` defines the required leading components, and
 * `initialize_state()` establishes their reference history. A size of zero
 * denotes a stateless model; callers still pass valid dummy rows to keep
 * addressing uniform.
 *
 * The tangent argument of every constitutive overload is a nullable pointer.
 * Passing `nullptr` requests the same stress and state update without an output
 * tangent. This is particularly important for nonlinear residual and line-search
 * evaluations, where an expensive algorithmic tangent would otherwise be built
 * and immediately discarded.
 */
struct Elasticity : public Castable {
    // Shared ownership used by material definitions
    using Ptr = std::shared_ptr<Elasticity>;

    virtual ~Elasticity() = default;

    // Material-point history contract. state_size() is the number of leading
    // scalar values consumed in every globally enumerated state row.
    // initialize_state() writes their constitutive reference values in place.
    virtual Index state_size() const;
    virtual void  initialize_state(Precision* state) const;

    // Every constitutive evaluation receives valid, separate state rows.
    // Implementations read old_state without modifying it and write all updated
    // history components to new_state when the output row is non-null. Tangent
    // output is optional for every kinematic formulation.

    // Total-Lagrangian three-dimensional response in the reference material
    // basis. Green-Lagrange strain, PK2 stress and dS/dE remain work-conjugate;
    // the owning section handles transformations to and from global coordinates.
    // The returned tangent is the symmetric part of the exact derivative.
    void evaluate(const GreenLagrangeStrain& strain,
                          const Precision*           old_state,
                          Precision*                 new_state,
                          PK2Stress&                 stress,
                          Mat6*                      tangent = nullptr) const;

    // Plane-stress response S33 = 0 at a shell material point. All components
    // except E_zz are prescribed; E_zz of the input is the start value of the
    // reduction. The tangent is condensed, with zz row and column zero.
    virtual void evaluate_plane_stress(const GreenLagrangeStrain& strain,
                                       const Precision*           old_state,
                                       Precision*                 new_state,
                                       PK2Stress&                 stress,
                                       Mat6*                      tangent = nullptr) const;

    // Uniaxial-stress response at a truss material point. Only E_xx is
    // prescribed; all other components of the input are start values and all
    // stresses except S_xx vanish. The tangent is condensed to its xx entry.
    virtual void evaluate_uniaxial_stress(const GreenLagrangeStrain& strain,
                                          const Precision*           old_state,
                                          Precision*                 new_state,
                                          PK2Stress&                 stress,
                                          Mat6*                      tangent = nullptr) const;

protected:
    // Exact constitutive response and derivative, before any symmetrization.
    // Models defined only in reduced stress states may leave this unimplemented.
    virtual void evaluate_exact(const GreenLagrangeStrain& strain,
                                const Precision*           old_state,
                                Precision*                 new_state,
                                PK2Stress&                 stress,
                                Mat6*                      tangent) const;

    // Solves S_free = 0 for the listed free Voigt components by Newton iteration
    // on the three-dimensional response and returns the statically condensed
    // stress and tangent. Free rows and columns of the tangent are zero.
    void evaluate_condensed(const GreenLagrangeStrain& strain,
                            const Precision*           old_state,
                            Precision*                 new_state,
                            PK2Stress&                 stress,
                            Mat6*                      tangent,
                            const std::vector<Index>&  free_components) const;
};

using ElasticityPtr = Elasticity::Ptr;

} // namespace material
} // namespace fem
