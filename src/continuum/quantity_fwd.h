#pragma once

namespace fem {

// The existing names remain the value-only form. Only one class template per
// physical measure exists; elements and material virtual interfaces need not
// change their argument types.
template<int N = 0, int Order = 0> struct StrainQuantity;
template<int N = 0, int Order = 0> struct DeformationGradientQuantity;
template<int N = 0, int Order = 0> struct CauchyGreenQuantity;
template<int N = 0, int Order = 0> struct RightCauchyGreenQuantity;
template<int N = 0, int Order = 0> struct LeftCauchyGreenQuantity;
template<int N = 0, int Order = 0> struct GreenLagrangeStrainQuantity;
template<int N = 0, int Order = 0> struct HenckyStrainQuantity;
template<int N = 0, int Order = 0> struct BeamGeneralizedStrainQuantity;
template<int N = 0, int Order = 0> struct ShellGeneralizedStrainQuantity;

using Strain = StrainQuantity<>;
using DeformationGradient = DeformationGradientQuantity<>;
using CauchyGreen = CauchyGreenQuantity<>;
using RightCauchyGreen = RightCauchyGreenQuantity<>;
using LeftCauchyGreen = LeftCauchyGreenQuantity<>;
using GreenLagrangeStrain = GreenLagrangeStrainQuantity<>;
using HenckyStrain = HenckyStrainQuantity<>;
using BeamGeneralizedStrain = BeamGeneralizedStrainQuantity<>;
using ShellGeneralizedStrain = ShellGeneralizedStrainQuantity<>;

} // namespace fem
