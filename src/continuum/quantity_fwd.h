/**
 * @file quantity_fwd.h
 * @brief Declares the continuum measure templates and their value-only names.
 *
 * Every measure is one class template in `fem::continuum` with the number of
 * independent inputs N and the highest stored derivative Order. The names in
 * `fem` denote the value-only form used by elements, sections and materials, so
 * `fem::GreenLagrangeStrain` is `continuum::GreenLagrangeStrain<0, 0>`.
 *
 * Code that only needs a declaration includes this header instead of declaring
 * the measures itself.
 *
 * @see quantity.h
 *
 * @author Finn Eggers
 * @date 02.01.2027
 */

#pragma once

namespace fem::continuum {

// Three-dimensional strain measures
template<int N = 0, int Order = 0> struct Strain;
template<int N = 0, int Order = 0> struct GreenLagrangeStrain;
template<int N = 0, int Order = 0> struct HenckyStrain;

// Deformation gradient and metrics
template<int N = 0, int Order = 0> struct DeformationGradient;
template<int N = 0, int Order = 0> struct CauchyGreen;
template<int N = 0, int Order = 0> struct RightCauchyGreen;
template<int N = 0, int Order = 0> struct LeftCauchyGreen;

// Generalized section strains
template<int N = 0, int Order = 0> struct BeamGeneralizedStrain;
template<int N = 0, int Order = 0> struct ShellGeneralizedStrain;

} // namespace fem::continuum

namespace fem {

// Three-dimensional strain measures
using Strain                 = continuum::Strain<>;
using GreenLagrangeStrain    = continuum::GreenLagrangeStrain<>;
using HenckyStrain           = continuum::HenckyStrain<>;

// Deformation gradient and metrics
using DeformationGradient    = continuum::DeformationGradient<>;
using CauchyGreen            = continuum::CauchyGreen<>;
using RightCauchyGreen       = continuum::RightCauchyGreen<>;
using LeftCauchyGreen        = continuum::LeftCauchyGreen<>;

// Generalized section strains
using BeamGeneralizedStrain  = continuum::BeamGeneralizedStrain<>;
using ShellGeneralizedStrain = continuum::ShellGeneralizedStrain<>;

} // namespace fem
