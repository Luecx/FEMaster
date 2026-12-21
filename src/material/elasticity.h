/**
 * @file elasticity.h
 * @brief Declares the common interface for elastic constitutive models.
 *
 * `Elasticity` separates element and section kinematics from constitutive
 * evaluation. Callers select the evaluation matching their stress state;
 * implementations return the work-conjugate stress and,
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

namespace fem {

struct GreenLagrangeStrain;
struct PK2Stress;

namespace material {

/**
 * @brief Polymorphic interface for solid, shell and truss elasticity.
 *
 * Every constitutive evaluation uses three-dimensional Green-Lagrange strain
 * with work-conjugate second Piola-Kirchhoff stress. Solids call `evaluate_volume()`
 * directly. Shells and trusses call `evaluate_plane_stress()` and
 * `evaluate_uniaxial_stress()`, which reduce the same three-dimensional
 * response by static condensation of the unconstrained strain components before
 * symmetrization. A
 * model only implements `evaluate_impl()` to support all element families.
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
    void evaluate_volume(
        const GreenLagrangeStrain& strain,
        const Precision* old_state,
        Precision* new_state,
        PK2Stress& stress,
        Mat6* tangent = nullptr
    ) const;

    // Plane-stress response S33 = 0 at a shell material point. All components
    // except E_zz are prescribed; E_zz of the input is the start value of the
    // reduction. The tangent is condensed, with zz row and column zero.
    // Returns the converged strain including the solved E_zz.
    GreenLagrangeStrain evaluate_plane_stress(
        const GreenLagrangeStrain& strain,
        const Precision* old_state,
        Precision* new_state,
        PK2Stress& stress,
        Mat6* tangent = nullptr
    ) const;

    // Uniaxial-stress response at a truss material point. Only E_xx is
    // prescribed; all other components of the input are start values and all
    // stresses except S_xx vanish. The tangent is condensed to its xx entry.
    // Returns the converged strain including all solved components.
    GreenLagrangeStrain evaluate_uniaxial_stress(
        const GreenLagrangeStrain& strain,
        const Precision* old_state,
        Precision* new_state,
        PK2Stress& stress,
        Mat6* tangent = nullptr
    ) const;

    // Exact constitutive response and derivative, before any symmetrization.
    virtual void evaluate_impl(
        const GreenLagrangeStrain& strain,
        const Precision* old_state,
        Precision* new_state,
        PK2Stress& stress,
        Mat6* tangent
    ) const = 0;

    // Solves A*S = 0 by Newton iteration and condenses the material tangent.
    // A is the 1x6 plane-stress or 5x6 uniaxial-stress selection matrix.
    // Its rows are orthonormal coordinate selectors; free rows and columns
    // of the returned tangent are zero. Returns the converged strain.
    template<int N>
    GreenLagrangeStrain evaluate_reduced(
        const GreenLagrangeStrain& strain,
        const Precision* old_state,
        Precision* new_state,
        PK2Stress& stress,
        Mat6* tangent,
        const StaticMatrix<N, 6>& A
    ) const;
};

using ElasticityPtr = Elasticity::Ptr;

} // namespace material
} // namespace fem
