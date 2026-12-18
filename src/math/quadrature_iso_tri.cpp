/**
 * @file quadrature_iso_tri.cpp
 * @brief Registers quadrature schemes for the isoparametric triangle.
 *
 * The definitions populate the global registry via the `REGISTER_SCHEME` macro.
 *
 * @see src/math/quadrature.h
 */

#include "quadrature.h"

namespace fem {
namespace math {
namespace quadrature {

namespace {
constexpr std::array<Point, 1> tri_constant{{Point(1.0 / 3.0, 1.0 / 3.0, 1.0 / 2.0)}};

constexpr std::array<Point, 3> tri_quadratic{{
    Point(1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0),
    Point(2.0 / 3.0, 1.0 / 6.0, 1.0 / 6.0),
    Point(1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0),
}};

constexpr std::array<Point, 4> tri_cubic{{
    Point(1.0 / 3.0, 1.0 / 3.0, -27.0 / 96.0),
    Point(1.0 / 5.0, 3.0 / 5.0, 25.0 / 96.0),
    Point(1.0 / 5.0, 1.0 / 5.0, 25.0 / 96.0),
    Point(3.0 / 5.0, 1.0 / 5.0, 25.0 / 96.0),
}};

// Six-point rule, exact for polynomials of total degree four
constexpr Precision tri_quartic_r  = fem::math::csqrt(38.0 - 44.0 * fem::math::csqrt(2.0 / 5.0));
constexpr Precision tri_quartic_q  = fem::math::csqrt(213125.0 - 53320.0 * fem::math::csqrt(10.0));
constexpr Precision tri_quartic_a  = (8.0 - fem::math::csqrt(10.0) + tri_quartic_r) / 18.0;
constexpr Precision tri_quartic_b  = (8.0 - fem::math::csqrt(10.0) - tri_quartic_r) / 18.0;
constexpr Precision tri_quartic_c  = 1.0 - 2.0 * tri_quartic_a;
constexpr Precision tri_quartic_d  = 1.0 - 2.0 * tri_quartic_b;

constexpr Precision tri_quartic_wa = (620.0 + tri_quartic_q) / 7440.0;
constexpr Precision tri_quartic_wb = (620.0 - tri_quartic_q) / 7440.0;

constexpr std::array<Point, 6> tri_quartic{{
    Point(tri_quartic_a, tri_quartic_a, tri_quartic_wa),
    Point(tri_quartic_a, tri_quartic_c, tri_quartic_wa),
    Point(tri_quartic_c, tri_quartic_a, tri_quartic_wa),
    Point(tri_quartic_b, tri_quartic_b, tri_quartic_wb),
    Point(tri_quartic_b, tri_quartic_d, tri_quartic_wb),
    Point(tri_quartic_d, tri_quartic_b, tri_quartic_wb),
}};

// Seven-point Radau rule, exact for polynomials of total degree five
constexpr Precision tri_quintic_a  = (6.0 - fem::math::csqrt(15.0)) / 21.0;
constexpr Precision tri_quintic_b  = (6.0 + fem::math::csqrt(15.0)) / 21.0;
constexpr Precision tri_quintic_c  = 1.0 - 2.0 * tri_quintic_a;
constexpr Precision tri_quintic_d  = 1.0 - 2.0 * tri_quintic_b;

constexpr Precision tri_quintic_w0 = 9.0 / 80.0;
constexpr Precision tri_quintic_wa = (155.0 - fem::math::csqrt(15.0)) / 2400.0;
constexpr Precision tri_quintic_wb = (155.0 + fem::math::csqrt(15.0)) / 2400.0;

constexpr std::array<Point, 7> tri_quintic{{
    Point(1.0 / 3.0    , 1.0 / 3.0    , tri_quintic_w0),
    Point(tri_quintic_a, tri_quintic_a, tri_quintic_wa),
    Point(tri_quintic_c, tri_quintic_a, tri_quintic_wa),
    Point(tri_quintic_a, tri_quintic_c, tri_quintic_wa),
    Point(tri_quintic_b, tri_quintic_b, tri_quintic_wb),
    Point(tri_quintic_d, tri_quintic_b, tri_quintic_wb),
    Point(tri_quintic_b, tri_quintic_d, tri_quintic_wb),
}};

// Collapsed tensor-product rules in closed form. The square [-1,1]^2 is
// mapped onto the unit triangle by
//
//     r = (1 + xi) / 2,   s = (1 + eta) / 2 (1 - r),
//
// whose Jacobian (1 - r) / 4 is part of the weights. The factor (1 - r) raises
// the degree in xi by one, so a 1D rule exact for degree d + 1 integrates every
// polynomial of total degree d exactly: 4-point Gauss-Legendre up to degree 6,
// 5-point Gauss-Legendre up to degree 8 and 7-point Gauss-Lobatto up to degree
// 10. Lobatto nodes at xi = 1 carry zero weight and are omitted.

// 4-point Gauss-Legendre rule on [-1, 1], exact for degree 7
constexpr Precision gauss4_a  = fem::math::csqrt(3.0 / 7.0 - 2.0 / 7.0 * fem::math::csqrt(6.0 / 5.0));
constexpr Precision gauss4_b  = fem::math::csqrt(3.0 / 7.0 + 2.0 / 7.0 * fem::math::csqrt(6.0 / 5.0));
constexpr Precision gauss4_wa = (18.0 + fem::math::csqrt(30.0)) / 36.0;
constexpr Precision gauss4_wb = (18.0 - fem::math::csqrt(30.0)) / 36.0;

constexpr std::array<Point, 16> tri_collapsed_gauss4{{
    Point((1.0 - gauss4_b) / 2.0, (1.0 - gauss4_b) / 2.0 * (1.0 + gauss4_b) / 2.0, gauss4_wb * gauss4_wb * (1.0 + gauss4_b) / 8.0),
    Point((1.0 - gauss4_b) / 2.0, (1.0 - gauss4_a) / 2.0 * (1.0 + gauss4_b) / 2.0, gauss4_wb * gauss4_wa * (1.0 + gauss4_b) / 8.0),
    Point((1.0 - gauss4_b) / 2.0, (1.0 + gauss4_a) / 2.0 * (1.0 + gauss4_b) / 2.0, gauss4_wb * gauss4_wa * (1.0 + gauss4_b) / 8.0),
    Point((1.0 - gauss4_b) / 2.0, (1.0 + gauss4_b) / 2.0 * (1.0 + gauss4_b) / 2.0, gauss4_wb * gauss4_wb * (1.0 + gauss4_b) / 8.0),
    Point((1.0 - gauss4_a) / 2.0, (1.0 - gauss4_b) / 2.0 * (1.0 + gauss4_a) / 2.0, gauss4_wa * gauss4_wb * (1.0 + gauss4_a) / 8.0),
    Point((1.0 - gauss4_a) / 2.0, (1.0 - gauss4_a) / 2.0 * (1.0 + gauss4_a) / 2.0, gauss4_wa * gauss4_wa * (1.0 + gauss4_a) / 8.0),
    Point((1.0 - gauss4_a) / 2.0, (1.0 + gauss4_a) / 2.0 * (1.0 + gauss4_a) / 2.0, gauss4_wa * gauss4_wa * (1.0 + gauss4_a) / 8.0),
    Point((1.0 - gauss4_a) / 2.0, (1.0 + gauss4_b) / 2.0 * (1.0 + gauss4_a) / 2.0, gauss4_wa * gauss4_wb * (1.0 + gauss4_a) / 8.0),
    Point((1.0 + gauss4_a) / 2.0, (1.0 - gauss4_b) / 2.0 * (1.0 - gauss4_a) / 2.0, gauss4_wa * gauss4_wb * (1.0 - gauss4_a) / 8.0),
    Point((1.0 + gauss4_a) / 2.0, (1.0 - gauss4_a) / 2.0 * (1.0 - gauss4_a) / 2.0, gauss4_wa * gauss4_wa * (1.0 - gauss4_a) / 8.0),
    Point((1.0 + gauss4_a) / 2.0, (1.0 + gauss4_a) / 2.0 * (1.0 - gauss4_a) / 2.0, gauss4_wa * gauss4_wa * (1.0 - gauss4_a) / 8.0),
    Point((1.0 + gauss4_a) / 2.0, (1.0 + gauss4_b) / 2.0 * (1.0 - gauss4_a) / 2.0, gauss4_wa * gauss4_wb * (1.0 - gauss4_a) / 8.0),
    Point((1.0 + gauss4_b) / 2.0, (1.0 - gauss4_b) / 2.0 * (1.0 - gauss4_b) / 2.0, gauss4_wb * gauss4_wb * (1.0 - gauss4_b) / 8.0),
    Point((1.0 + gauss4_b) / 2.0, (1.0 - gauss4_a) / 2.0 * (1.0 - gauss4_b) / 2.0, gauss4_wb * gauss4_wa * (1.0 - gauss4_b) / 8.0),
    Point((1.0 + gauss4_b) / 2.0, (1.0 + gauss4_a) / 2.0 * (1.0 - gauss4_b) / 2.0, gauss4_wb * gauss4_wa * (1.0 - gauss4_b) / 8.0),
    Point((1.0 + gauss4_b) / 2.0, (1.0 + gauss4_b) / 2.0 * (1.0 - gauss4_b) / 2.0, gauss4_wb * gauss4_wb * (1.0 - gauss4_b) / 8.0),
}};

// 5-point Gauss-Legendre rule on [-1, 1], exact for degree 9
constexpr Precision gauss5_a  = fem::math::csqrt(5.0 - 2.0 * fem::math::csqrt(10.0 / 7.0)) / 3.0;
constexpr Precision gauss5_b  = fem::math::csqrt(5.0 + 2.0 * fem::math::csqrt(10.0 / 7.0)) / 3.0;
constexpr Precision gauss5_w0 = 128.0 / 225.0;
constexpr Precision gauss5_wa = (322.0 + 13.0 * fem::math::csqrt(70.0)) / 900.0;
constexpr Precision gauss5_wb = (322.0 - 13.0 * fem::math::csqrt(70.0)) / 900.0;

constexpr std::array<Point, 25> tri_collapsed_gauss5{{
    Point((1.0 - gauss5_b) / 2.0, (1.0 - gauss5_b) / 2.0 * (1.0 + gauss5_b) / 2.0, gauss5_wb * gauss5_wb * (1.0 + gauss5_b) / 8.0),
    Point((1.0 - gauss5_b) / 2.0, (1.0 - gauss5_a) / 2.0 * (1.0 + gauss5_b) / 2.0, gauss5_wb * gauss5_wa * (1.0 + gauss5_b) / 8.0),
    Point((1.0 - gauss5_b) / 2.0,  1.0 / 2.0 * (1.0 + gauss5_b) / 2.0,             gauss5_wb * gauss5_w0 * (1.0 + gauss5_b) / 8.0),
    Point((1.0 - gauss5_b) / 2.0, (1.0 + gauss5_a) / 2.0 * (1.0 + gauss5_b) / 2.0, gauss5_wb * gauss5_wa * (1.0 + gauss5_b) / 8.0),
    Point((1.0 - gauss5_b) / 2.0, (1.0 + gauss5_b) / 2.0 * (1.0 + gauss5_b) / 2.0, gauss5_wb * gauss5_wb * (1.0 + gauss5_b) / 8.0),
    Point((1.0 - gauss5_a) / 2.0, (1.0 - gauss5_b) / 2.0 * (1.0 + gauss5_a) / 2.0, gauss5_wa * gauss5_wb * (1.0 + gauss5_a) / 8.0),
    Point((1.0 - gauss5_a) / 2.0, (1.0 - gauss5_a) / 2.0 * (1.0 + gauss5_a) / 2.0, gauss5_wa * gauss5_wa * (1.0 + gauss5_a) / 8.0),
    Point((1.0 - gauss5_a) / 2.0,  1.0 / 2.0 * (1.0 + gauss5_a) / 2.0,             gauss5_wa * gauss5_w0 * (1.0 + gauss5_a) / 8.0),
    Point((1.0 - gauss5_a) / 2.0, (1.0 + gauss5_a) / 2.0 * (1.0 + gauss5_a) / 2.0, gauss5_wa * gauss5_wa * (1.0 + gauss5_a) / 8.0),
    Point((1.0 - gauss5_a) / 2.0, (1.0 + gauss5_b) / 2.0 * (1.0 + gauss5_a) / 2.0, gauss5_wa * gauss5_wb * (1.0 + gauss5_a) / 8.0),
    Point( 1.0 / 2.0,             (1.0 - gauss5_b) / 2.0 * 1.0 / 2.0,              gauss5_w0 * gauss5_wb / 8.0),
    Point( 1.0 / 2.0,             (1.0 - gauss5_a) / 2.0 * 1.0 / 2.0,              gauss5_w0 * gauss5_wa / 8.0),
    Point( 1.0 / 2.0,              1.0 / 4.0,                                      gauss5_w0 * gauss5_w0 / 8.0),
    Point( 1.0 / 2.0,             (1.0 + gauss5_a) / 2.0 * 1.0 / 2.0,              gauss5_w0 * gauss5_wa / 8.0),
    Point( 1.0 / 2.0,             (1.0 + gauss5_b) / 2.0 * 1.0 / 2.0,              gauss5_w0 * gauss5_wb / 8.0),
    Point((1.0 + gauss5_a) / 2.0, (1.0 - gauss5_b) / 2.0 * (1.0 - gauss5_a) / 2.0, gauss5_wa * gauss5_wb * (1.0 - gauss5_a) / 8.0),
    Point((1.0 + gauss5_a) / 2.0, (1.0 - gauss5_a) / 2.0 * (1.0 - gauss5_a) / 2.0, gauss5_wa * gauss5_wa * (1.0 - gauss5_a) / 8.0),
    Point((1.0 + gauss5_a) / 2.0,  1.0 / 2.0 * (1.0 - gauss5_a) / 2.0,             gauss5_wa * gauss5_w0 * (1.0 - gauss5_a) / 8.0),
    Point((1.0 + gauss5_a) / 2.0, (1.0 + gauss5_a) / 2.0 * (1.0 - gauss5_a) / 2.0, gauss5_wa * gauss5_wa * (1.0 - gauss5_a) / 8.0),
    Point((1.0 + gauss5_a) / 2.0, (1.0 + gauss5_b) / 2.0 * (1.0 - gauss5_a) / 2.0, gauss5_wa * gauss5_wb * (1.0 - gauss5_a) / 8.0),
    Point((1.0 + gauss5_b) / 2.0, (1.0 - gauss5_b) / 2.0 * (1.0 - gauss5_b) / 2.0, gauss5_wb * gauss5_wb * (1.0 - gauss5_b) / 8.0),
    Point((1.0 + gauss5_b) / 2.0, (1.0 - gauss5_a) / 2.0 * (1.0 - gauss5_b) / 2.0, gauss5_wb * gauss5_wa * (1.0 - gauss5_b) / 8.0),
    Point((1.0 + gauss5_b) / 2.0,  1.0 / 2.0 * (1.0 - gauss5_b) / 2.0,             gauss5_wb * gauss5_w0 * (1.0 - gauss5_b) / 8.0),
    Point((1.0 + gauss5_b) / 2.0, (1.0 + gauss5_a) / 2.0 * (1.0 - gauss5_b) / 2.0, gauss5_wb * gauss5_wa * (1.0 - gauss5_b) / 8.0),
    Point((1.0 + gauss5_b) / 2.0, (1.0 + gauss5_b) / 2.0 * (1.0 - gauss5_b) / 2.0, gauss5_wb * gauss5_wb * (1.0 - gauss5_b) / 8.0),
}};

// 7-point Gauss-Lobatto rule on [-1, 1], exact for degree 11
constexpr Precision lobatto7_a  = fem::math::csqrt(5.0 / 11.0 - 2.0 / 11.0 * fem::math::csqrt(5.0 / 3.0));
constexpr Precision lobatto7_b  = fem::math::csqrt(5.0 / 11.0 + 2.0 / 11.0 * fem::math::csqrt(5.0 / 3.0));
constexpr Precision lobatto7_w0 = 256.0 / 525.0;
constexpr Precision lobatto7_wa = (124.0 + 7.0 * fem::math::csqrt(15.0)) / 350.0;
constexpr Precision lobatto7_wb = (124.0 - 7.0 * fem::math::csqrt(15.0)) / 350.0;
constexpr Precision lobatto7_we = 1.0 / 21.0;

constexpr std::array<Point, 42> tri_collapsed_lobatto7{{
    Point( 0.0,                      0.0,                                                lobatto7_we * lobatto7_we / 4.0),
    Point( 0.0,                     (1.0 - lobatto7_b) / 2.0,                            lobatto7_we * lobatto7_wb / 4.0),
    Point( 0.0,                     (1.0 - lobatto7_a) / 2.0,                            lobatto7_we * lobatto7_wa / 4.0),
    Point( 0.0,                      1.0 / 2.0,                                          lobatto7_we * lobatto7_w0 / 4.0),
    Point( 0.0,                     (1.0 + lobatto7_a) / 2.0,                            lobatto7_we * lobatto7_wa / 4.0),
    Point( 0.0,                     (1.0 + lobatto7_b) / 2.0,                            lobatto7_we * lobatto7_wb / 4.0),
    Point( 0.0,                      1.0,                                                lobatto7_we * lobatto7_we / 4.0),
    Point((1.0 - lobatto7_b) / 2.0,  0.0,                                                lobatto7_wb * lobatto7_we * (1.0 + lobatto7_b) / 8.0),
    Point((1.0 - lobatto7_b) / 2.0, (1.0 - lobatto7_b) / 2.0 * (1.0 + lobatto7_b) / 2.0, lobatto7_wb * lobatto7_wb * (1.0 + lobatto7_b) / 8.0),
    Point((1.0 - lobatto7_b) / 2.0, (1.0 - lobatto7_a) / 2.0 * (1.0 + lobatto7_b) / 2.0, lobatto7_wb * lobatto7_wa * (1.0 + lobatto7_b) / 8.0),
    Point((1.0 - lobatto7_b) / 2.0,  1.0 / 2.0 * (1.0 + lobatto7_b) / 2.0,               lobatto7_wb * lobatto7_w0 * (1.0 + lobatto7_b) / 8.0),
    Point((1.0 - lobatto7_b) / 2.0, (1.0 + lobatto7_a) / 2.0 * (1.0 + lobatto7_b) / 2.0, lobatto7_wb * lobatto7_wa * (1.0 + lobatto7_b) / 8.0),
    Point((1.0 - lobatto7_b) / 2.0, (1.0 + lobatto7_b) / 2.0 * (1.0 + lobatto7_b) / 2.0, lobatto7_wb * lobatto7_wb * (1.0 + lobatto7_b) / 8.0),
    Point((1.0 - lobatto7_b) / 2.0, (1.0 + lobatto7_b) / 2.0,                            lobatto7_wb * lobatto7_we * (1.0 + lobatto7_b) / 8.0),
    Point((1.0 - lobatto7_a) / 2.0,  0.0,                                                lobatto7_wa * lobatto7_we * (1.0 + lobatto7_a) / 8.0),
    Point((1.0 - lobatto7_a) / 2.0, (1.0 - lobatto7_b) / 2.0 * (1.0 + lobatto7_a) / 2.0, lobatto7_wa * lobatto7_wb * (1.0 + lobatto7_a) / 8.0),
    Point((1.0 - lobatto7_a) / 2.0, (1.0 - lobatto7_a) / 2.0 * (1.0 + lobatto7_a) / 2.0, lobatto7_wa * lobatto7_wa * (1.0 + lobatto7_a) / 8.0),
    Point((1.0 - lobatto7_a) / 2.0,  1.0 / 2.0 * (1.0 + lobatto7_a) / 2.0,               lobatto7_wa * lobatto7_w0 * (1.0 + lobatto7_a) / 8.0),
    Point((1.0 - lobatto7_a) / 2.0, (1.0 + lobatto7_a) / 2.0 * (1.0 + lobatto7_a) / 2.0, lobatto7_wa * lobatto7_wa * (1.0 + lobatto7_a) / 8.0),
    Point((1.0 - lobatto7_a) / 2.0, (1.0 + lobatto7_b) / 2.0 * (1.0 + lobatto7_a) / 2.0, lobatto7_wa * lobatto7_wb * (1.0 + lobatto7_a) / 8.0),
    Point((1.0 - lobatto7_a) / 2.0, (1.0 + lobatto7_a) / 2.0,                            lobatto7_wa * lobatto7_we * (1.0 + lobatto7_a) / 8.0),
    Point( 1.0 / 2.0,                0.0,                                                lobatto7_w0 * lobatto7_we / 8.0),
    Point( 1.0 / 2.0,               (1.0 - lobatto7_b) / 2.0 * 1.0 / 2.0,                lobatto7_w0 * lobatto7_wb / 8.0),
    Point( 1.0 / 2.0,               (1.0 - lobatto7_a) / 2.0 * 1.0 / 2.0,                lobatto7_w0 * lobatto7_wa / 8.0),
    Point( 1.0 / 2.0,                1.0 / 4.0,                                          lobatto7_w0 * lobatto7_w0 / 8.0),
    Point( 1.0 / 2.0,               (1.0 + lobatto7_a) / 2.0 * 1.0 / 2.0,                lobatto7_w0 * lobatto7_wa / 8.0),
    Point( 1.0 / 2.0,               (1.0 + lobatto7_b) / 2.0 * 1.0 / 2.0,                lobatto7_w0 * lobatto7_wb / 8.0),
    Point( 1.0 / 2.0,                1.0 / 2.0,                                          lobatto7_w0 * lobatto7_we / 8.0),
    Point((1.0 + lobatto7_a) / 2.0,  0.0,                                                lobatto7_wa * lobatto7_we * (1.0 - lobatto7_a) / 8.0),
    Point((1.0 + lobatto7_a) / 2.0, (1.0 - lobatto7_b) / 2.0 * (1.0 - lobatto7_a) / 2.0, lobatto7_wa * lobatto7_wb * (1.0 - lobatto7_a) / 8.0),
    Point((1.0 + lobatto7_a) / 2.0, (1.0 - lobatto7_a) / 2.0 * (1.0 - lobatto7_a) / 2.0, lobatto7_wa * lobatto7_wa * (1.0 - lobatto7_a) / 8.0),
    Point((1.0 + lobatto7_a) / 2.0,  1.0 / 2.0 * (1.0 - lobatto7_a) / 2.0,               lobatto7_wa * lobatto7_w0 * (1.0 - lobatto7_a) / 8.0),
    Point((1.0 + lobatto7_a) / 2.0, (1.0 + lobatto7_a) / 2.0 * (1.0 - lobatto7_a) / 2.0, lobatto7_wa * lobatto7_wa * (1.0 - lobatto7_a) / 8.0),
    Point((1.0 + lobatto7_a) / 2.0, (1.0 + lobatto7_b) / 2.0 * (1.0 - lobatto7_a) / 2.0, lobatto7_wa * lobatto7_wb * (1.0 - lobatto7_a) / 8.0),
    Point((1.0 + lobatto7_a) / 2.0, (1.0 - lobatto7_a) / 2.0,                            lobatto7_wa * lobatto7_we * (1.0 - lobatto7_a) / 8.0),
    Point((1.0 + lobatto7_b) / 2.0,  0.0,                                                lobatto7_wb * lobatto7_we * (1.0 - lobatto7_b) / 8.0),
    Point((1.0 + lobatto7_b) / 2.0, (1.0 - lobatto7_b) / 2.0 * (1.0 - lobatto7_b) / 2.0, lobatto7_wb * lobatto7_wb * (1.0 - lobatto7_b) / 8.0),
    Point((1.0 + lobatto7_b) / 2.0, (1.0 - lobatto7_a) / 2.0 * (1.0 - lobatto7_b) / 2.0, lobatto7_wb * lobatto7_wa * (1.0 - lobatto7_b) / 8.0),
    Point((1.0 + lobatto7_b) / 2.0,  1.0 / 2.0 * (1.0 - lobatto7_b) / 2.0,               lobatto7_wb * lobatto7_w0 * (1.0 - lobatto7_b) / 8.0),
    Point((1.0 + lobatto7_b) / 2.0, (1.0 + lobatto7_a) / 2.0 * (1.0 - lobatto7_b) / 2.0, lobatto7_wb * lobatto7_wa * (1.0 - lobatto7_b) / 8.0),
    Point((1.0 + lobatto7_b) / 2.0, (1.0 + lobatto7_b) / 2.0 * (1.0 - lobatto7_b) / 2.0, lobatto7_wb * lobatto7_wb * (1.0 - lobatto7_b) / 8.0),
    Point((1.0 + lobatto7_b) / 2.0, (1.0 - lobatto7_b) / 2.0,                            lobatto7_wb * lobatto7_we * (1.0 - lobatto7_b) / 8.0),
}};
} // namespace

REGISTER_SCHEME(DOMAIN_ISO_TRI, ORDER_CONSTANT,  tri_constant);
REGISTER_SCHEME(DOMAIN_ISO_TRI, ORDER_LINEAR,    tri_constant);
REGISTER_SCHEME(DOMAIN_ISO_TRI, ORDER_QUADRATIC, tri_quadratic);
REGISTER_SCHEME(DOMAIN_ISO_TRI, ORDER_CUBIC,     tri_cubic);
REGISTER_SCHEME(DOMAIN_ISO_TRI, ORDER_QUARTIC,   tri_quartic);
REGISTER_SCHEME(DOMAIN_ISO_TRI, ORDER_QUINTIC,   tri_quintic);
REGISTER_SCHEME(DOMAIN_ISO_TRI, ORDER_SEXTIC,    tri_collapsed_gauss4);
REGISTER_SCHEME(DOMAIN_ISO_TRI, ORDER_SEPTIC,    tri_collapsed_gauss5);
REGISTER_SCHEME(DOMAIN_ISO_TRI, ORDER_OCTIC,     tri_collapsed_gauss5);
REGISTER_SCHEME(DOMAIN_ISO_TRI, ORDER_NONIC,     tri_collapsed_lobatto7);
REGISTER_SCHEME(DOMAIN_ISO_TRI, ORDER_DECIC,     tri_collapsed_lobatto7);
} // namespace quadrature
} // namespace math
} // namespace fem
