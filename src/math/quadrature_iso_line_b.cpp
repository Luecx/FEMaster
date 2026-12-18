/**
 * @file quadrature_iso_line_b.cpp
 * @brief Registers quadrature schemes for the isoparametric line on [0, 1].
 *
 * Order k uses the n-point Gauss-Legendre rule with n = floor(k / 2) + 1,
 * the smallest rule integrating degree k exactly (2n - 1 >= k).
 * The rules are mapped from [-1, 1] onto [0, 1].
 *
 * @see src/math/quadrature.h
 * @see src/math/quadrature_rules.h
 */

#include "quadrature.h"
#include "quadrature_rules.h"

namespace fem {
namespace math {
namespace quadrature {

// Gauss-Legendre rules mapped onto [0, 1]
REGISTER_SCHEME(DOMAIN_ISO_LINE_B, ORDER_CONSTANT,  Scheme::to_unit_interval(gauss_legendre_1));
REGISTER_SCHEME(DOMAIN_ISO_LINE_B, ORDER_LINEAR,    Scheme::to_unit_interval(gauss_legendre_1));
REGISTER_SCHEME(DOMAIN_ISO_LINE_B, ORDER_QUADRATIC, Scheme::to_unit_interval(gauss_legendre_2));
REGISTER_SCHEME(DOMAIN_ISO_LINE_B, ORDER_CUBIC,     Scheme::to_unit_interval(gauss_legendre_2));
REGISTER_SCHEME(DOMAIN_ISO_LINE_B, ORDER_QUARTIC,   Scheme::to_unit_interval(gauss_legendre_3));
REGISTER_SCHEME(DOMAIN_ISO_LINE_B, ORDER_QUINTIC,   Scheme::to_unit_interval(gauss_legendre_3));
REGISTER_SCHEME(DOMAIN_ISO_LINE_B, ORDER_SEXTIC,    Scheme::to_unit_interval(gauss_legendre_4));
REGISTER_SCHEME(DOMAIN_ISO_LINE_B, ORDER_SEPTIC,    Scheme::to_unit_interval(gauss_legendre_4));
REGISTER_SCHEME(DOMAIN_ISO_LINE_B, ORDER_OCTIC,     Scheme::to_unit_interval(gauss_legendre_5));
REGISTER_SCHEME(DOMAIN_ISO_LINE_B, ORDER_NONIC,     Scheme::to_unit_interval(gauss_legendre_5));
REGISTER_SCHEME(DOMAIN_ISO_LINE_B, ORDER_DECIC,     Scheme::to_unit_interval(gauss_legendre_6));

} // namespace quadrature
} // namespace math
} // namespace fem
