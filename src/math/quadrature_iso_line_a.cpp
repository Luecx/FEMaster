/**
 * @file quadrature_iso_line_a.cpp
 * @brief Registers quadrature schemes for the isoparametric line on [-1, 1].
 *
 * Order k uses the n-point Gauss-Legendre rule with n = floor(k / 2) + 1,
 * the smallest rule integrating degree k exactly (2n - 1 >= k).
 *
 * @see src/math/quadrature.h
 * @see src/math/quadrature_rules.h
 */

#include "quadrature.h"
#include "quadrature_rules.h"

namespace fem {
namespace math {
namespace quadrature {

// Gauss-Legendre rules directly
REGISTER_SCHEME(DOMAIN_ISO_LINE_A, ORDER_CONSTANT,  gauss_legendre_1);
REGISTER_SCHEME(DOMAIN_ISO_LINE_A, ORDER_LINEAR,    gauss_legendre_1);
REGISTER_SCHEME(DOMAIN_ISO_LINE_A, ORDER_QUADRATIC, gauss_legendre_2);
REGISTER_SCHEME(DOMAIN_ISO_LINE_A, ORDER_CUBIC,     gauss_legendre_2);
REGISTER_SCHEME(DOMAIN_ISO_LINE_A, ORDER_QUARTIC,   gauss_legendre_3);
REGISTER_SCHEME(DOMAIN_ISO_LINE_A, ORDER_QUINTIC,   gauss_legendre_3);
REGISTER_SCHEME(DOMAIN_ISO_LINE_A, ORDER_SEXTIC,    gauss_legendre_4);
REGISTER_SCHEME(DOMAIN_ISO_LINE_A, ORDER_SEPTIC,    gauss_legendre_4);
REGISTER_SCHEME(DOMAIN_ISO_LINE_A, ORDER_OCTIC,     gauss_legendre_5);
REGISTER_SCHEME(DOMAIN_ISO_LINE_A, ORDER_NONIC,     gauss_legendre_5);
REGISTER_SCHEME(DOMAIN_ISO_LINE_A, ORDER_DECIC,     gauss_legendre_6);

} // namespace quadrature
} // namespace math
} // namespace fem
