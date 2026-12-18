/**
 * @file radiation.h
 * @brief Defines diffuse-gray surface radiation against an ambient environment.
 *
 * Radiation couples the unknown surface temperature to a prescribed ambient
 * temperature through the Stefan-Boltzmann law. In contrast to convection the
 * outward heat flow is quartic in the temperature, so the condition provides
 * both the nonlinear heat flow and its consistent temperature tangent for the
 * Newton iteration of the heat-transfer analysis.
 *
 * @see Convection
 * @see model::SurfaceInterface::integrate_scalar_shape_vector
 * @see model::SurfaceInterface::integrate_scalar_shape_matrix
 *
 * @author Finn Eggers
 * @date 18.12.2026
 */

#pragma once

#include "../condition.h"
#include "../../constraints/types/equation.h"
#include "../../core/types_eig.h"
#include "../../data/field.h"
#include "../../data/region.h"

namespace fem::bc {

/**
 * @brief Applies Stefan-Boltzmann radiation on a compiled surface region.
 *
 * The surface exchanges heat with a large isothermal environment at unit view
 * factor. With outward flux
 *
 *     q_n = epsilon sigma (T^4 - T_inf^4),
 *
 * the finite-element weak form contributes the outward heat flow
 *
 *     g_i = integral_Gamma epsilon sigma (T^4 - T_inf^4) N_i dGamma
 *
 * and its consistent tangent
 *
 *     J_ij = integral_Gamma 4 epsilon sigma T^3 N_i N_j dGamma.
 *
 * All temperatures are absolute (Kelvin). The optional amplitude scales the
 * product epsilon sigma, not the ambient temperature.
 */
struct Radiation : Condition {
    // Types
    using Ptr = std::shared_ptr<Radiation>;

    // Stefan-Boltzmann constant in SI units
    static constexpr Precision sigma_si = Precision(5.670374419e-8);

    // Polynomial degree of the radiation law in the temperature
    static constexpr Index law_degree = 4;

    // Compiled surfaces exchanging heat with the surrounding environment
    model::SurfaceRegion::Ptr region_ = nullptr;

    // Emissivity, absolute ambient temperature and Stefan-Boltzmann constant
    Precision emissivity_          = Precision(0);
    Precision ambient_temperature_ = Precision(0);
    Precision stefan_boltzmann_    = sigma_si;

    // Evaluate and validate the effective coefficient epsilon * sigma * scale
    // shared by the heat flow and its tangent.
    Precision coefficient(Precision scale) const;

    // Accumulate the outward heat flow g(T) and its tangent dg/dT into storage
    // indexed by active temperature DOFs. Negative trial temperatures at
    // quadrature points are extended with zero emission for Newton
    // globalization; physical is set to false for such trial states.
    void assemble(
        const model::ModelData&  model_data,
        const model::SystemDofs& system_dof_ids,
        const DynamicVector&     temperature,
        DynamicVector&           heat,
        TripletList&             tangent,
        Precision                scale,
        bool&                    physical
    ) const;

    // Subtract the outward heat flow at the current target temperature from
    // the nodal load and optionally append the corresponding load tangent.
    void apply(
        model::ModelData&        model_data,
        model::Field&            load,
        TripletList*             load_tangent,
        constraint::Equations&   constraints,
        const model::SystemDofs& system_dof_ids,
        TripletList&             system_matrix,
        Precision                scale
    ) override;

    // Condition-history identity: true if other replaces this definition on OP=MOD
    bool same_target(const Condition& other, bool identified) const override;

    // Diagnostics
    std::string str() const override;
};

} // namespace fem::bc
