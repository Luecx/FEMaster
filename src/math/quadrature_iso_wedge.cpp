/**
 * @file quadrature_iso_wedge.cpp
 * @brief Registers quadrature schemes for the isoparametric wedge.
 *
 * Wedge schemes are products of a triangle rule in (r, s) and a
 * Gauss-Legendre rule along t; the triangle points vary fastest.
 *
 * @see src/math/quadrature.h
 * @see src/math/quadrature_rules.h
 */

#include "quadrature.h"
#include "quadrature_rules.h"

namespace fem {
namespace math {
namespace quadrature {

// Triangle rules in (r, s) extruded with Gauss-Legendre rules along t. The
// super orders use one more line point than the in-plane degree requires.
REGISTER_SCHEME(DOMAIN_ISO_WEDGE, ORDER_CONSTANT,        Scheme::extrude(triangle_1, gauss_legendre_2, 2));
REGISTER_SCHEME(DOMAIN_ISO_WEDGE, ORDER_SUPER_LINEAR,    Scheme::extrude(triangle_1, gauss_legendre_2, 2));
REGISTER_SCHEME(DOMAIN_ISO_WEDGE, ORDER_SUPER_QUADRATIC, Scheme::extrude(triangle_2, gauss_legendre_3, 2));

} // namespace quadrature
} // namespace math
} // namespace fem
