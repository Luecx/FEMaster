/**
 * @file quadrature_iso_hex.cpp
 * @brief Registers quadrature schemes for the isoparametric hexahedron.
 *
 * Order k uses the n-point Gauss-Legendre rule with n = floor(k / 2) + 1,
 * the smallest rule integrating degree k exactly (2n - 1 >= k).
 * Tensor products of the line rules integrate degree k in each direction;
 * r varies fastest, t slowest.
 *
 * @see src/math/quadrature.h
 * @see src/math/quadrature_rules.h
 */

#include "quadrature.h"
#include "quadrature_rules.h"

namespace fem {
namespace math {
namespace quadrature {

// Tensor products of Gauss-Legendre rules in r, s and t
REGISTER_SCHEME(DOMAIN_ISO_HEX, ORDER_CONSTANT,  Scheme::extrude(Scheme::extrude(gauss_legendre_1, gauss_legendre_1, 1), gauss_legendre_1, 2));
REGISTER_SCHEME(DOMAIN_ISO_HEX, ORDER_LINEAR,    Scheme::extrude(Scheme::extrude(gauss_legendre_1, gauss_legendre_1, 1), gauss_legendre_1, 2));
REGISTER_SCHEME(DOMAIN_ISO_HEX, ORDER_QUADRATIC, Scheme::extrude(Scheme::extrude(gauss_legendre_2, gauss_legendre_2, 1), gauss_legendre_2, 2));
REGISTER_SCHEME(DOMAIN_ISO_HEX, ORDER_CUBIC,     Scheme::extrude(Scheme::extrude(gauss_legendre_2, gauss_legendre_2, 1), gauss_legendre_2, 2));
REGISTER_SCHEME(DOMAIN_ISO_HEX, ORDER_QUARTIC,   Scheme::extrude(Scheme::extrude(gauss_legendre_3, gauss_legendre_3, 1), gauss_legendre_3, 2));
REGISTER_SCHEME(DOMAIN_ISO_HEX, ORDER_QUINTIC,   Scheme::extrude(Scheme::extrude(gauss_legendre_3, gauss_legendre_3, 1), gauss_legendre_3, 2));
REGISTER_SCHEME(DOMAIN_ISO_HEX, ORDER_SEXTIC,    Scheme::extrude(Scheme::extrude(gauss_legendre_4, gauss_legendre_4, 1), gauss_legendre_4, 2));
REGISTER_SCHEME(DOMAIN_ISO_HEX, ORDER_SEPTIC,    Scheme::extrude(Scheme::extrude(gauss_legendre_4, gauss_legendre_4, 1), gauss_legendre_4, 2));
REGISTER_SCHEME(DOMAIN_ISO_HEX, ORDER_OCTIC,     Scheme::extrude(Scheme::extrude(gauss_legendre_5, gauss_legendre_5, 1), gauss_legendre_5, 2));
REGISTER_SCHEME(DOMAIN_ISO_HEX, ORDER_NONIC,     Scheme::extrude(Scheme::extrude(gauss_legendre_5, gauss_legendre_5, 1), gauss_legendre_5, 2));
REGISTER_SCHEME(DOMAIN_ISO_HEX, ORDER_DECIC,     Scheme::extrude(Scheme::extrude(gauss_legendre_6, gauss_legendre_6, 1), gauss_legendre_6, 2));

} // namespace quadrature
} // namespace math
} // namespace fem
