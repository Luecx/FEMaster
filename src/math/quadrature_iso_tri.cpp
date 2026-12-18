/**
 * @file quadrature_iso_tri.cpp
 * @brief Registers quadrature schemes for the isoparametric triangle.
 *
 * Order k uses the symmetric triangle rule of degree k; the constant order
 * uses the centroid rule.
 *
 * @see src/math/quadrature.h
 * @see src/math/quadrature_rules.h
 */

#include "quadrature.h"
#include "quadrature_rules.h"

namespace fem {
namespace math {
namespace quadrature {

// Symmetric triangle rules
REGISTER_SCHEME(DOMAIN_ISO_TRI, ORDER_CONSTANT,  triangle_1);
REGISTER_SCHEME(DOMAIN_ISO_TRI, ORDER_LINEAR,    triangle_1);
REGISTER_SCHEME(DOMAIN_ISO_TRI, ORDER_QUADRATIC, triangle_2);
REGISTER_SCHEME(DOMAIN_ISO_TRI, ORDER_CUBIC,     triangle_3);
REGISTER_SCHEME(DOMAIN_ISO_TRI, ORDER_QUARTIC,   triangle_4);
REGISTER_SCHEME(DOMAIN_ISO_TRI, ORDER_QUINTIC,   triangle_5);
REGISTER_SCHEME(DOMAIN_ISO_TRI, ORDER_SEXTIC,    triangle_6);
REGISTER_SCHEME(DOMAIN_ISO_TRI, ORDER_SEPTIC,    triangle_7);
REGISTER_SCHEME(DOMAIN_ISO_TRI, ORDER_OCTIC,     triangle_8);
REGISTER_SCHEME(DOMAIN_ISO_TRI, ORDER_NONIC,     triangle_9);
REGISTER_SCHEME(DOMAIN_ISO_TRI, ORDER_DECIC,     triangle_10);

} // namespace quadrature
} // namespace math
} // namespace fem
