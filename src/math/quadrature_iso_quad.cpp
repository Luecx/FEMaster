/**
 * @file quadrature_iso_quad.cpp
 * @brief Registers quadrature schemes for the isoparametric quadrilateral.
 *
 * Order k uses the n-point Gauss-Legendre rule with n = floor(k / 2) + 1,
 * the smallest rule integrating degree k exactly (2n - 1 >= k).
 * Tensor products of the line rules integrate degree k in each direction;
 * r varies fastest.
 *
 * @see src/math/quadrature.h
 * @see src/math/quadrature_rules.h
 */

#include "quadrature.h"
#include "quadrature_rules.h"

namespace fem {
namespace math {
namespace quadrature {

// Tensor products of Gauss-Legendre rules in r and s
REGISTER_SCHEME(DOMAIN_ISO_QUAD, ORDER_CONSTANT,  Scheme::extrude(gauss_legendre_1, gauss_legendre_1, 1));
REGISTER_SCHEME(DOMAIN_ISO_QUAD, ORDER_LINEAR,    Scheme::extrude(gauss_legendre_1, gauss_legendre_1, 1));
REGISTER_SCHEME(DOMAIN_ISO_QUAD, ORDER_QUADRATIC, Scheme::extrude(gauss_legendre_2, gauss_legendre_2, 1));
REGISTER_SCHEME(DOMAIN_ISO_QUAD, ORDER_CUBIC,     Scheme::extrude(gauss_legendre_2, gauss_legendre_2, 1));
REGISTER_SCHEME(DOMAIN_ISO_QUAD, ORDER_QUARTIC,   Scheme::extrude(gauss_legendre_3, gauss_legendre_3, 1));
REGISTER_SCHEME(DOMAIN_ISO_QUAD, ORDER_QUINTIC,   Scheme::extrude(gauss_legendre_3, gauss_legendre_3, 1));
REGISTER_SCHEME(DOMAIN_ISO_QUAD, ORDER_SEXTIC,    Scheme::extrude(gauss_legendre_4, gauss_legendre_4, 1));
REGISTER_SCHEME(DOMAIN_ISO_QUAD, ORDER_SEPTIC,    Scheme::extrude(gauss_legendre_4, gauss_legendre_4, 1));
REGISTER_SCHEME(DOMAIN_ISO_QUAD, ORDER_OCTIC,     Scheme::extrude(gauss_legendre_5, gauss_legendre_5, 1));
REGISTER_SCHEME(DOMAIN_ISO_QUAD, ORDER_NONIC,     Scheme::extrude(gauss_legendre_5, gauss_legendre_5, 1));
REGISTER_SCHEME(DOMAIN_ISO_QUAD, ORDER_DECIC,     Scheme::extrude(gauss_legendre_6, gauss_legendre_6, 1));

} // namespace quadrature
} // namespace math
} // namespace fem
