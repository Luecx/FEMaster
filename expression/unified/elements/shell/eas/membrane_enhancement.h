#pragma once
#include "../../../expression.h"
namespace unified_shell::complete {
using namespace fem::tensor_expression;
// Four parent membrane modes, with the center transform and reference
// surface-measure ratio. Enhanced strains have zero weighted mean.
template<Expr A,Expr P,Expr W>
constexpr auto membrane_enhancement(double r,double s,A alpha,P center,W center_weight,W weight) {
    auto modes=stack(r*at<0>(alpha),s*at<1>(alpha),
                     r*at<2>(alpha)+s*at<3>(alpha));
    auto membrane=(center_weight/weight)*(center*modes);
    return concatenate<0>(membrane,alpha.graph->template constant<Shape<5>>(0));
}
}
