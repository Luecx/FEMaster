/**
 * @file neo_hooke_elasticity.h
 * @brief Declares compressible isotropic Neo-Hookean elasticity.
 *
 * The finite-strain response follows the decoupled Abaqus-type potential
 *
 *     W = C10 (I1_bar - 3) + (J - 1)^2 / D1.
 *
 * Solid evaluation returns second Piola-Kirchhoff stress and, when requested,
 * its consistent material tangent. Shells and trusses use the generic
 * plane-stress and uniaxial-stress reductions of `Elasticity`.
 *
 * @see Elasticity
 *
 * @author Finn Eggers
 * @date 07.08.2026
 */

#pragma once

#include "elasticity.h"

namespace fem {

struct RightCauchyGreen;

} // namespace fem

namespace fem::material {

/**
 * @brief Stateless compressible isotropic Neo-Hookean material.
 *
 * The three-dimensional formulation is expressed through the right Cauchy-
 * Green tensor in the reference material basis. Its constitutive output is
 * second Piola-Kirchhoff stress and, optionally, the consistent derivative with
 * respect to Green-Lagrange strain in engineering-Voigt ordering.
 *
 * The three-dimensional response skips tangent assembly entirely when the
 * caller passes a null tangent pointer. The model has no history, so the
 * common material-point state remains unchanged.
 */
struct NeoHookeElasticity : Elasticity {
    // Input potential parameters and derived infinitesimal moduli
    Precision c10;
    Precision d1;
    Precision mu{};
    Precision bulk{};
    Precision lame_lambda{};

    // Construct the model from the isochoric coefficient C10 and volumetric
    // penalty parameter D1. The infinitesimal shear, bulk and Lamé moduli are
    // derived once for reference.
    NeoHookeElasticity(Precision c10_in, Precision d1_in);

    // Full finite-strain response. Green-Lagrange strain is mapped to C = I+2E;
    // the expensive analytic tangent is assembled only when requested.
protected:
    void evaluate_exact(const GreenLagrangeStrain&       strain,
                  const Precision*                 old_state,
                  Precision*                       new_state,
                  PK2Stress&                       stress,
                  Mat6*                            tangent) const override;

private:
    // Evaluate full PK2 stress from a positive-definite right Cauchy-Green
    // tensor. The analytic dS/dE matrix is assembled only for a non-null tangent.
    void evaluate_full(const RightCauchyGreen& right_cauchy_green,
                       PK2Stress&              stress,
                       Mat6*                   tangent = nullptr) const;
};

} // namespace fem::material
