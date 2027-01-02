#pragma once

namespace fem {

// One template per physical measure. The default arguments select its
// value-only form, including in material and section interfaces.
template<int N = 0, int Order = 0> struct Strain;
template<int N = 0, int Order = 0> struct DeformationGradient;
template<int N = 0, int Order = 0> struct CauchyGreen;
template<int N = 0, int Order = 0> struct RightCauchyGreen;
template<int N = 0, int Order = 0> struct LeftCauchyGreen;
template<int N = 0, int Order = 0> struct GreenLagrangeStrain;
template<int N = 0, int Order = 0> struct HenckyStrain;
template<int N = 0, int Order = 0> struct BeamGeneralizedStrain;
template<int N = 0, int Order = 0> struct ShellGeneralizedStrain;

} // namespace fem
