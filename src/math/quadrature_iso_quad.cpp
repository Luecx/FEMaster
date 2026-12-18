/**
 * @file quadrature_iso_quad.cpp
 * @brief Registers quadrature schemes for the isoparametric quadrilateral.
 *
 * @see src/math/quadrature.h
 */

#include "quadrature.h"

namespace fem {
namespace math {
namespace quadrature {

namespace {
constexpr std::array<Point, 1> quad_linear{{Point(0.0, 0.0, 0.0, 4.0)}};

constexpr std::array<Point, 4> quad_quadratic{{
    Point(fem::math::csqrt(3.0) / 3.0, fem::math::csqrt(3.0) / 3.0, 1.0),
    Point(-fem::math::csqrt(3.0) / 3.0, fem::math::csqrt(3.0) / 3.0, 1.0),
    Point(-fem::math::csqrt(3.0) / 3.0, -fem::math::csqrt(3.0) / 3.0, 1.0),
    Point(fem::math::csqrt(3.0) / 3.0, -fem::math::csqrt(3.0) / 3.0, 1.0),
}};

constexpr std::array<Point, 9> quad_quartic{{
    Point(-fem::math::csqrt(0.6), -fem::math::csqrt(0.6), 25.0 / 81.0),
    Point(0.0, -fem::math::csqrt(0.6), 40.0 / 81.0),
    Point(fem::math::csqrt(0.6), -fem::math::csqrt(0.6), 25.0 / 81.0),
    Point(-fem::math::csqrt(0.6), 0.0, 40.0 / 81.0),
    Point(0.0, 0.0, 64.0 / 81.0),
    Point(fem::math::csqrt(0.6), 0.0, 40.0 / 81.0),
    Point(-fem::math::csqrt(0.6), fem::math::csqrt(0.6), 25.0 / 81.0),
    Point(0.0, fem::math::csqrt(0.6), 40.0 / 81.0),
    Point(fem::math::csqrt(0.6), fem::math::csqrt(0.6), 25.0 / 81.0),
}};

// Tensor products of the 4- and 5-point Gauss-Legendre and the 7-point
// Gauss-Lobatto rule in closed form. An n-point Gauss-Legendre rule is exact
// for degree 2n - 1, the 7-point Gauss-Lobatto rule for degree 11. Lobatto is
// used for the highest orders because the 6-point Gauss-Legendre nodes have
// no closed form in real radicals.

// 4-point Gauss-Legendre rule on [-1, 1], exact for degree 7
constexpr Precision gauss4_a  = fem::math::csqrt(3.0 / 7.0 - 2.0 / 7.0 * fem::math::csqrt(6.0 / 5.0));
constexpr Precision gauss4_b  = fem::math::csqrt(3.0 / 7.0 + 2.0 / 7.0 * fem::math::csqrt(6.0 / 5.0));
constexpr Precision gauss4_wa = (18.0 + fem::math::csqrt(30.0)) / 36.0;
constexpr Precision gauss4_wb = (18.0 - fem::math::csqrt(30.0)) / 36.0;

constexpr std::array<Point, 16> quad_gauss4{{
    Point(-gauss4_b, -gauss4_b, gauss4_wb * gauss4_wb),
    Point(-gauss4_a, -gauss4_b, gauss4_wa * gauss4_wb),
    Point( gauss4_a, -gauss4_b, gauss4_wa * gauss4_wb),
    Point( gauss4_b, -gauss4_b, gauss4_wb * gauss4_wb),
    Point(-gauss4_b, -gauss4_a, gauss4_wb * gauss4_wa),
    Point(-gauss4_a, -gauss4_a, gauss4_wa * gauss4_wa),
    Point( gauss4_a, -gauss4_a, gauss4_wa * gauss4_wa),
    Point( gauss4_b, -gauss4_a, gauss4_wb * gauss4_wa),
    Point(-gauss4_b,  gauss4_a, gauss4_wb * gauss4_wa),
    Point(-gauss4_a,  gauss4_a, gauss4_wa * gauss4_wa),
    Point( gauss4_a,  gauss4_a, gauss4_wa * gauss4_wa),
    Point( gauss4_b,  gauss4_a, gauss4_wb * gauss4_wa),
    Point(-gauss4_b,  gauss4_b, gauss4_wb * gauss4_wb),
    Point(-gauss4_a,  gauss4_b, gauss4_wa * gauss4_wb),
    Point( gauss4_a,  gauss4_b, gauss4_wa * gauss4_wb),
    Point( gauss4_b,  gauss4_b, gauss4_wb * gauss4_wb),
}};

// 5-point Gauss-Legendre rule on [-1, 1], exact for degree 9
constexpr Precision gauss5_a  = fem::math::csqrt(5.0 - 2.0 * fem::math::csqrt(10.0 / 7.0)) / 3.0;
constexpr Precision gauss5_b  = fem::math::csqrt(5.0 + 2.0 * fem::math::csqrt(10.0 / 7.0)) / 3.0;
constexpr Precision gauss5_w0 = 128.0 / 225.0;
constexpr Precision gauss5_wa = (322.0 + 13.0 * fem::math::csqrt(70.0)) / 900.0;
constexpr Precision gauss5_wb = (322.0 - 13.0 * fem::math::csqrt(70.0)) / 900.0;

constexpr std::array<Point, 25> quad_gauss5{{
    Point(-gauss5_b, -gauss5_b, gauss5_wb * gauss5_wb),
    Point(-gauss5_a, -gauss5_b, gauss5_wa * gauss5_wb),
    Point( 0.0,      -gauss5_b, gauss5_w0 * gauss5_wb),
    Point( gauss5_a, -gauss5_b, gauss5_wa * gauss5_wb),
    Point( gauss5_b, -gauss5_b, gauss5_wb * gauss5_wb),
    Point(-gauss5_b, -gauss5_a, gauss5_wb * gauss5_wa),
    Point(-gauss5_a, -gauss5_a, gauss5_wa * gauss5_wa),
    Point( 0.0,      -gauss5_a, gauss5_w0 * gauss5_wa),
    Point( gauss5_a, -gauss5_a, gauss5_wa * gauss5_wa),
    Point( gauss5_b, -gauss5_a, gauss5_wb * gauss5_wa),
    Point(-gauss5_b,  0.0,      gauss5_wb * gauss5_w0),
    Point(-gauss5_a,  0.0,      gauss5_wa * gauss5_w0),
    Point( 0.0,       0.0,      gauss5_w0 * gauss5_w0),
    Point( gauss5_a,  0.0,      gauss5_wa * gauss5_w0),
    Point( gauss5_b,  0.0,      gauss5_wb * gauss5_w0),
    Point(-gauss5_b,  gauss5_a, gauss5_wb * gauss5_wa),
    Point(-gauss5_a,  gauss5_a, gauss5_wa * gauss5_wa),
    Point( 0.0,       gauss5_a, gauss5_w0 * gauss5_wa),
    Point( gauss5_a,  gauss5_a, gauss5_wa * gauss5_wa),
    Point( gauss5_b,  gauss5_a, gauss5_wb * gauss5_wa),
    Point(-gauss5_b,  gauss5_b, gauss5_wb * gauss5_wb),
    Point(-gauss5_a,  gauss5_b, gauss5_wa * gauss5_wb),
    Point( 0.0,       gauss5_b, gauss5_w0 * gauss5_wb),
    Point( gauss5_a,  gauss5_b, gauss5_wa * gauss5_wb),
    Point( gauss5_b,  gauss5_b, gauss5_wb * gauss5_wb),
}};

// 7-point Gauss-Lobatto rule on [-1, 1], exact for degree 11
constexpr Precision lobatto7_a  = fem::math::csqrt(5.0 / 11.0 - 2.0 / 11.0 * fem::math::csqrt(5.0 / 3.0));
constexpr Precision lobatto7_b  = fem::math::csqrt(5.0 / 11.0 + 2.0 / 11.0 * fem::math::csqrt(5.0 / 3.0));
constexpr Precision lobatto7_w0 = 256.0 / 525.0;
constexpr Precision lobatto7_wa = (124.0 + 7.0 * fem::math::csqrt(15.0)) / 350.0;
constexpr Precision lobatto7_wb = (124.0 - 7.0 * fem::math::csqrt(15.0)) / 350.0;
constexpr Precision lobatto7_we = 1.0 / 21.0;

constexpr std::array<Point, 49> quad_lobatto7{{
    Point(-1.0,        -1.0,        lobatto7_we * lobatto7_we),
    Point(-lobatto7_b, -1.0,        lobatto7_wb * lobatto7_we),
    Point(-lobatto7_a, -1.0,        lobatto7_wa * lobatto7_we),
    Point( 0.0,        -1.0,        lobatto7_w0 * lobatto7_we),
    Point( lobatto7_a, -1.0,        lobatto7_wa * lobatto7_we),
    Point( lobatto7_b, -1.0,        lobatto7_wb * lobatto7_we),
    Point( 1.0,        -1.0,        lobatto7_we * lobatto7_we),
    Point(-1.0,        -lobatto7_b, lobatto7_we * lobatto7_wb),
    Point(-lobatto7_b, -lobatto7_b, lobatto7_wb * lobatto7_wb),
    Point(-lobatto7_a, -lobatto7_b, lobatto7_wa * lobatto7_wb),
    Point( 0.0,        -lobatto7_b, lobatto7_w0 * lobatto7_wb),
    Point( lobatto7_a, -lobatto7_b, lobatto7_wa * lobatto7_wb),
    Point( lobatto7_b, -lobatto7_b, lobatto7_wb * lobatto7_wb),
    Point( 1.0,        -lobatto7_b, lobatto7_we * lobatto7_wb),
    Point(-1.0,        -lobatto7_a, lobatto7_we * lobatto7_wa),
    Point(-lobatto7_b, -lobatto7_a, lobatto7_wb * lobatto7_wa),
    Point(-lobatto7_a, -lobatto7_a, lobatto7_wa * lobatto7_wa),
    Point( 0.0,        -lobatto7_a, lobatto7_w0 * lobatto7_wa),
    Point( lobatto7_a, -lobatto7_a, lobatto7_wa * lobatto7_wa),
    Point( lobatto7_b, -lobatto7_a, lobatto7_wb * lobatto7_wa),
    Point( 1.0,        -lobatto7_a, lobatto7_we * lobatto7_wa),
    Point(-1.0,         0.0,        lobatto7_we * lobatto7_w0),
    Point(-lobatto7_b,  0.0,        lobatto7_wb * lobatto7_w0),
    Point(-lobatto7_a,  0.0,        lobatto7_wa * lobatto7_w0),
    Point( 0.0,         0.0,        lobatto7_w0 * lobatto7_w0),
    Point( lobatto7_a,  0.0,        lobatto7_wa * lobatto7_w0),
    Point( lobatto7_b,  0.0,        lobatto7_wb * lobatto7_w0),
    Point( 1.0,         0.0,        lobatto7_we * lobatto7_w0),
    Point(-1.0,         lobatto7_a, lobatto7_we * lobatto7_wa),
    Point(-lobatto7_b,  lobatto7_a, lobatto7_wb * lobatto7_wa),
    Point(-lobatto7_a,  lobatto7_a, lobatto7_wa * lobatto7_wa),
    Point( 0.0,         lobatto7_a, lobatto7_w0 * lobatto7_wa),
    Point( lobatto7_a,  lobatto7_a, lobatto7_wa * lobatto7_wa),
    Point( lobatto7_b,  lobatto7_a, lobatto7_wb * lobatto7_wa),
    Point( 1.0,         lobatto7_a, lobatto7_we * lobatto7_wa),
    Point(-1.0,         lobatto7_b, lobatto7_we * lobatto7_wb),
    Point(-lobatto7_b,  lobatto7_b, lobatto7_wb * lobatto7_wb),
    Point(-lobatto7_a,  lobatto7_b, lobatto7_wa * lobatto7_wb),
    Point( 0.0,         lobatto7_b, lobatto7_w0 * lobatto7_wb),
    Point( lobatto7_a,  lobatto7_b, lobatto7_wa * lobatto7_wb),
    Point( lobatto7_b,  lobatto7_b, lobatto7_wb * lobatto7_wb),
    Point( 1.0,         lobatto7_b, lobatto7_we * lobatto7_wb),
    Point(-1.0,         1.0,        lobatto7_we * lobatto7_we),
    Point(-lobatto7_b,  1.0,        lobatto7_wb * lobatto7_we),
    Point(-lobatto7_a,  1.0,        lobatto7_wa * lobatto7_we),
    Point( 0.0,         1.0,        lobatto7_w0 * lobatto7_we),
    Point( lobatto7_a,  1.0,        lobatto7_wa * lobatto7_we),
    Point( lobatto7_b,  1.0,        lobatto7_wb * lobatto7_we),
    Point( 1.0,         1.0,        lobatto7_we * lobatto7_we),
}};
} // namespace

REGISTER_SCHEME(DOMAIN_ISO_QUAD, ORDER_CONSTANT,  quad_linear);
REGISTER_SCHEME(DOMAIN_ISO_QUAD, ORDER_LINEAR,    quad_linear);
REGISTER_SCHEME(DOMAIN_ISO_QUAD, ORDER_QUADRATIC, quad_quadratic);
REGISTER_SCHEME(DOMAIN_ISO_QUAD, ORDER_CUBIC,     quad_quadratic);
REGISTER_SCHEME(DOMAIN_ISO_QUAD, ORDER_QUARTIC,   quad_quartic);
REGISTER_SCHEME(DOMAIN_ISO_QUAD, ORDER_QUINTIC,   quad_quartic);
REGISTER_SCHEME(DOMAIN_ISO_QUAD, ORDER_SEXTIC,    quad_gauss4);
REGISTER_SCHEME(DOMAIN_ISO_QUAD, ORDER_SEPTIC,    quad_gauss4);
REGISTER_SCHEME(DOMAIN_ISO_QUAD, ORDER_OCTIC,     quad_gauss5);
REGISTER_SCHEME(DOMAIN_ISO_QUAD, ORDER_NONIC,     quad_gauss5);
REGISTER_SCHEME(DOMAIN_ISO_QUAD, ORDER_DECIC,     quad_lobatto7);
} // namespace quadrature
} // namespace math
} // namespace fem

