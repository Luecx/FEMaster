/**
 * @file quadrature_rules.h
 * @brief Defines the base quadrature rules from which all registered schemes are built.
 *
 * Two families are defined once: Gauss-Legendre rules on the line [-1, 1] and
 * symmetric rules on the unit triangle. Line, quadrilateral, hexahedron and
 * wedge schemes are derived from them by interval mapping and tensor products
 * (see Scheme::extrude and Scheme::to_unit_interval); the triangle schemes use
 * the triangle rules directly. Nodes and weights are given in closed form
 * wherever one exists in fractions and square roots.
 *
 * @see src/math/quadrature.h
 *
 * @author Finn Eggers
 * @date 18.12.2026
 */

#pragma once

#include "csqrt.h"
#include "quadrature.h"

#include <array>

namespace fem::math::quadrature {

//
// Gauss-Legendre rules on [-1, 1]
//
// The n nodes of the n-point rule are the roots of the Legendre polynomial
// P_n, the weights follow from
//
//     w_i = 2 / ((1 - x_i^2) P_n'(x_i)^2).
//
// An n-point rule integrates polynomials up to degree 2n - 1 exactly. Since
// P_n is even or odd, its roots are those of a polynomial in x^2 of degree
// floor(n / 2), which yields closed forms in fractions and square roots up to
// n = 5. Nodes are ordered ascending.
//


// 1 point: P_1 = x
inline constexpr std::array<Point, 1> gauss_legendre_1{{
    Point( 0.0, 2.0),
}};

// 2 points: P_2 = (3x^2 - 1) / 2, x = +-sqrt(1/3), w = 1
inline constexpr Precision gauss_legendre_2_x = fem::math::csqrt(1.0 / 3.0);

inline constexpr std::array<Point, 2> gauss_legendre_2{{
    Point(-gauss_legendre_2_x, 1.0),
    Point( gauss_legendre_2_x, 1.0),
}};

// 3 points: P_3 = (5x^3 - 3x) / 2, x = 0, +-sqrt(3/5), w = 8/9, 5/9
inline constexpr Precision gauss_legendre_3_x = fem::math::csqrt(3.0 / 5.0);

inline constexpr std::array<Point, 3> gauss_legendre_3{{
    Point(-gauss_legendre_3_x, 5.0 / 9.0),
    Point( 0.0,                8.0 / 9.0),
    Point( gauss_legendre_3_x, 5.0 / 9.0),
}};

// 4 points: P_4 = (35x^4 - 30x^2 + 3) / 8
//     x^2 = 3/7 -+ 2/7 sqrt(6/5),  w = (18 +- sqrt(30)) / 36
inline constexpr Precision gauss_legendre_4_a  = fem::math::csqrt(3.0 / 7.0 - 2.0 / 7.0 * fem::math::csqrt(6.0 / 5.0));
inline constexpr Precision gauss_legendre_4_b  = fem::math::csqrt(3.0 / 7.0 + 2.0 / 7.0 * fem::math::csqrt(6.0 / 5.0));
inline constexpr Precision gauss_legendre_4_wa = (18.0 + fem::math::csqrt(30.0)) / 36.0;
inline constexpr Precision gauss_legendre_4_wb = (18.0 - fem::math::csqrt(30.0)) / 36.0;

inline constexpr std::array<Point, 4> gauss_legendre_4{{
    Point(-gauss_legendre_4_b, gauss_legendre_4_wb),
    Point(-gauss_legendre_4_a, gauss_legendre_4_wa),
    Point( gauss_legendre_4_a, gauss_legendre_4_wa),
    Point( gauss_legendre_4_b, gauss_legendre_4_wb),
}};

// 5 points: P_5 = (63x^5 - 70x^3 + 15x) / 8
//     x = 0, x^2 = (5 -+ 2 sqrt(10/7)) / 9,  w = 128/225, (322 +- 13 sqrt(70)) / 900
inline constexpr Precision gauss_legendre_5_a  = fem::math::csqrt(5.0 - 2.0 * fem::math::csqrt(10.0 / 7.0)) / 3.0;
inline constexpr Precision gauss_legendre_5_b  = fem::math::csqrt(5.0 + 2.0 * fem::math::csqrt(10.0 / 7.0)) / 3.0;
inline constexpr Precision gauss_legendre_5_wa = (322.0 + 13.0 * fem::math::csqrt(70.0)) / 900.0;
inline constexpr Precision gauss_legendre_5_wb = (322.0 - 13.0 * fem::math::csqrt(70.0)) / 900.0;

inline constexpr std::array<Point, 5> gauss_legendre_5{{
    Point(-gauss_legendre_5_b, gauss_legendre_5_wb),
    Point(-gauss_legendre_5_a, gauss_legendre_5_wa),
    Point( 0.0,                128.0 / 225.0),
    Point( gauss_legendre_5_a, gauss_legendre_5_wa),
    Point( gauss_legendre_5_b, gauss_legendre_5_wb),
}};

// 6 points: P_6 = (231x^6 - 315x^4 + 105x^2 - 5) / 16
//
// With y = x^2 the nodes solve a cubic with three real roots, which has no
// closed form in real square roots. Its trigonometric solution is
//
//     x_k^2 = 5/11 + 4 sqrt(15) / 33 cos(arccos(sqrt(15) / 35) / 3 - 2 pi k / 3),   k = 0, 1, 2,
//
// and the weights simplify to
//
//     w = 128 / (441 x^2 (1 - x^2) (33x^4 - 30x^2 + 5)^2).
//
// The values are stored directly to avoid trigonometric evaluation.
inline constexpr Precision gauss_legendre_6_a  = 0.2386191860831969086305017;
inline constexpr Precision gauss_legendre_6_b  = 0.6612093864662645136613996;
inline constexpr Precision gauss_legendre_6_c  = 0.9324695142031520278123016;
inline constexpr Precision gauss_legendre_6_wa = 0.4679139345726910473898703;
inline constexpr Precision gauss_legendre_6_wb = 0.3607615730481386075698335;
inline constexpr Precision gauss_legendre_6_wc = 0.1713244923791703450402961;

inline constexpr std::array<Point, 6> gauss_legendre_6{{
    Point(-gauss_legendre_6_c, gauss_legendre_6_wc),
    Point(-gauss_legendre_6_b, gauss_legendre_6_wb),
    Point(-gauss_legendre_6_a, gauss_legendre_6_wa),
    Point( gauss_legendre_6_a, gauss_legendre_6_wa),
    Point( gauss_legendre_6_b, gauss_legendre_6_wb),
    Point( gauss_legendre_6_c, gauss_legendre_6_wc),
}};

//
// Symmetric rules on the unit triangle r, s >= 0, r + s <= 1 (area 1/2)
//
// Points are grouped into orbits under the symmetries of the triangle,
// written in barycentric coordinates (l1, l2, l3) with r = l1 and s = l2:
//
//     S3   (1/3, 1/3, 1/3)                          1 point
//     S21  (a, a, 1 - 2a) and its permutations      3 points
//     S111 (a, b, 1 - a - b) and its permutations   6 points
//
// The rule of degree k integrates every polynomial of total degree k exactly.
//

// Degree 1: centroid
inline constexpr std::array<Point, 1> triangle_1{{
    Point(1.0 / 3.0, 1.0 / 3.0, 1.0 / 2.0),
}};

// Degree 2: one S21 orbit with a = 1/6
inline constexpr std::array<Point, 3> triangle_2{{
    Point(1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0),
    Point(2.0 / 3.0, 1.0 / 6.0, 1.0 / 6.0),
    Point(1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0),
}};

// Degree 3: centroid with negative weight and one S21 orbit with a = 1/5
inline constexpr std::array<Point, 4> triangle_3{{
    Point(1.0 / 3.0, 1.0 / 3.0, -27.0 / 96.0),
    Point(1.0 / 5.0, 3.0 / 5.0, 25.0 / 96.0),
    Point(1.0 / 5.0, 1.0 / 5.0, 25.0 / 96.0),
    Point(3.0 / 5.0, 1.0 / 5.0, 25.0 / 96.0),
}};

// Degree 4: two S21 orbits
//     a = (8 - sqrt(10) +- sqrt(38 - 44 sqrt(2/5))) / 18,  w = (620 +- sqrt(213125 - 53320 sqrt(10))) / 7440
inline constexpr Precision triangle_4_r  = fem::math::csqrt(38.0 - 44.0 * fem::math::csqrt(2.0 / 5.0));
inline constexpr Precision triangle_4_q  = fem::math::csqrt(213125.0 - 53320.0 * fem::math::csqrt(10.0));
inline constexpr Precision triangle_4_a  = (8.0 - fem::math::csqrt(10.0) + triangle_4_r) / 18.0;
inline constexpr Precision triangle_4_b  = (8.0 - fem::math::csqrt(10.0) - triangle_4_r) / 18.0;
inline constexpr Precision triangle_4_c  = 1.0 - 2.0 * triangle_4_a;
inline constexpr Precision triangle_4_d  = 1.0 - 2.0 * triangle_4_b;
inline constexpr Precision triangle_4_wa = (620.0 + triangle_4_q) / 7440.0;
inline constexpr Precision triangle_4_wb = (620.0 - triangle_4_q) / 7440.0;

inline constexpr std::array<Point, 6> triangle_4{{
    Point(triangle_4_a, triangle_4_a, triangle_4_wa),
    Point(triangle_4_a, triangle_4_c, triangle_4_wa),
    Point(triangle_4_c, triangle_4_a, triangle_4_wa),
    Point(triangle_4_b, triangle_4_b, triangle_4_wb),
    Point(triangle_4_b, triangle_4_d, triangle_4_wb),
    Point(triangle_4_d, triangle_4_b, triangle_4_wb),
}};

// Degree 5: centroid and two S21 orbits (Radau)
//     a = (6 -+ sqrt(15)) / 21,  w = 9/80, (155 -+ sqrt(15)) / 2400
inline constexpr Precision triangle_5_a  = (6.0 - fem::math::csqrt(15.0)) / 21.0;
inline constexpr Precision triangle_5_b  = (6.0 + fem::math::csqrt(15.0)) / 21.0;
inline constexpr Precision triangle_5_c  = 1.0 - 2.0 * triangle_5_a;
inline constexpr Precision triangle_5_d  = 1.0 - 2.0 * triangle_5_b;
inline constexpr Precision triangle_5_wa = (155.0 - fem::math::csqrt(15.0)) / 2400.0;
inline constexpr Precision triangle_5_wb = (155.0 + fem::math::csqrt(15.0)) / 2400.0;

inline constexpr std::array<Point, 7> triangle_5{{
    Point(1.0 / 3.0,    1.0 / 3.0,    9.0 / 80.0),
    Point(triangle_5_a, triangle_5_a, triangle_5_wa),
    Point(triangle_5_c, triangle_5_a, triangle_5_wa),
    Point(triangle_5_a, triangle_5_c, triangle_5_wa),
    Point(triangle_5_b, triangle_5_b, triangle_5_wb),
    Point(triangle_5_d, triangle_5_b, triangle_5_wb),
    Point(triangle_5_b, triangle_5_d, triangle_5_wb),
}};

// Degrees 6 to 10: positive interior rules with Dunavant's orbit structure.
// The orbit parameters solve the nonlinear moment equations and have no
// closed form; they were computed to 50 digits and are stored rounded.

// Degree 6: 12 points, 2 x S21, 1 x S111
inline constexpr Precision triangle_6_a1   = 0.24928674517091043;
inline constexpr Precision triangle_6_a1_c = 1.0 - 2.0 * triangle_6_a1;
inline constexpr Precision triangle_6_wa1  = 0.058393137863189684;
inline constexpr Precision triangle_6_a2   = 0.06308901449150223;
inline constexpr Precision triangle_6_a2_c = 1.0 - 2.0 * triangle_6_a2;
inline constexpr Precision triangle_6_wa2  = 0.02542245318510341;
inline constexpr Precision triangle_6_b1   = 0.053145049844816945;
inline constexpr Precision triangle_6_c1   = 0.3103524510337844;
inline constexpr Precision triangle_6_d1   = 1.0 - triangle_6_b1 - triangle_6_c1;
inline constexpr Precision triangle_6_wb1  = 0.041425537809186785;

inline constexpr std::array<Point, 12> triangle_6{{
    Point(triangle_6_a1,   triangle_6_a1,   triangle_6_wa1),
    Point(triangle_6_a1,   triangle_6_a1_c, triangle_6_wa1),
    Point(triangle_6_a1_c, triangle_6_a1,   triangle_6_wa1),
    Point(triangle_6_a2,   triangle_6_a2,   triangle_6_wa2),
    Point(triangle_6_a2,   triangle_6_a2_c, triangle_6_wa2),
    Point(triangle_6_a2_c, triangle_6_a2,   triangle_6_wa2),
    Point(triangle_6_b1,   triangle_6_c1,   triangle_6_wb1),
    Point(triangle_6_c1,   triangle_6_b1,   triangle_6_wb1),
    Point(triangle_6_b1,   triangle_6_d1,   triangle_6_wb1),
    Point(triangle_6_d1,   triangle_6_b1,   triangle_6_wb1),
    Point(triangle_6_c1,   triangle_6_d1,   triangle_6_wb1),
    Point(triangle_6_d1,   triangle_6_c1,   triangle_6_wb1),
}};

// Degree 7: 15 points, 3 x S21, 1 x S111
inline constexpr Precision triangle_7_a1   = 0.4742919500567208;
inline constexpr Precision triangle_7_a1_c = 1.0 - 2.0 * triangle_7_a1;
inline constexpr Precision triangle_7_wa1  = 0.03629653527050835;
inline constexpr Precision triangle_7_a2   = 0.24210685841741525;
inline constexpr Precision triangle_7_a2_c = 1.0 - 2.0 * triangle_7_a2;
inline constexpr Precision triangle_7_wa2  = 0.06356828443702098;
inline constexpr Precision triangle_7_a3   = 0.042668743561821744;
inline constexpr Precision triangle_7_a3_c = 1.0 - 2.0 * triangle_7_a3;
inline constexpr Precision triangle_7_wa3  = 0.01156430095618037;
inline constexpr Precision triangle_7_b1   = 0.048021814700981304;
inline constexpr Precision triangle_7_c1   = 0.7394731913510753;
inline constexpr Precision triangle_7_d1   = 1.0 - triangle_7_b1 - triangle_7_c1;
inline constexpr Precision triangle_7_wb1  = 0.02761877300147848;

inline constexpr std::array<Point, 15> triangle_7{{
    Point(triangle_7_a1,   triangle_7_a1,   triangle_7_wa1),
    Point(triangle_7_a1,   triangle_7_a1_c, triangle_7_wa1),
    Point(triangle_7_a1_c, triangle_7_a1,   triangle_7_wa1),
    Point(triangle_7_a2,   triangle_7_a2,   triangle_7_wa2),
    Point(triangle_7_a2,   triangle_7_a2_c, triangle_7_wa2),
    Point(triangle_7_a2_c, triangle_7_a2,   triangle_7_wa2),
    Point(triangle_7_a3,   triangle_7_a3,   triangle_7_wa3),
    Point(triangle_7_a3,   triangle_7_a3_c, triangle_7_wa3),
    Point(triangle_7_a3_c, triangle_7_a3,   triangle_7_wa3),
    Point(triangle_7_b1,   triangle_7_c1,   triangle_7_wb1),
    Point(triangle_7_c1,   triangle_7_b1,   triangle_7_wb1),
    Point(triangle_7_b1,   triangle_7_d1,   triangle_7_wb1),
    Point(triangle_7_d1,   triangle_7_b1,   triangle_7_wb1),
    Point(triangle_7_c1,   triangle_7_d1,   triangle_7_wb1),
    Point(triangle_7_d1,   triangle_7_c1,   triangle_7_wb1),
}};

// Degree 8: 16 points, 1 x S3, 3 x S21, 1 x S111
inline constexpr Precision triangle_8_w0   = 0.07215780383889359;
inline constexpr Precision triangle_8_a1   = 0.05054722831703098;
inline constexpr Precision triangle_8_a1_c = 1.0 - 2.0 * triangle_8_a1;
inline constexpr Precision triangle_8_wa1  = 0.01622924881159904;
inline constexpr Precision triangle_8_a2   = 0.1705693077517602;
inline constexpr Precision triangle_8_a2_c = 1.0 - 2.0 * triangle_8_a2;
inline constexpr Precision triangle_8_wa2  = 0.05160868526735912;
inline constexpr Precision triangle_8_a3   = 0.4592925882927232;
inline constexpr Precision triangle_8_a3_c = 1.0 - 2.0 * triangle_8_a3;
inline constexpr Precision triangle_8_wa3  = 0.04754581713364231;
inline constexpr Precision triangle_8_b1   = 0.2631128296346381;
inline constexpr Precision triangle_8_c1   = 0.7284923929554042;
inline constexpr Precision triangle_8_d1   = 1.0 - triangle_8_b1 - triangle_8_c1;
inline constexpr Precision triangle_8_wb1  = 0.013615157087217496;

inline constexpr std::array<Point, 16> triangle_8{{
    Point(1.0 / 3.0,       1.0 / 3.0,       triangle_8_w0),
    Point(triangle_8_a1,   triangle_8_a1,   triangle_8_wa1),
    Point(triangle_8_a1,   triangle_8_a1_c, triangle_8_wa1),
    Point(triangle_8_a1_c, triangle_8_a1,   triangle_8_wa1),
    Point(triangle_8_a2,   triangle_8_a2,   triangle_8_wa2),
    Point(triangle_8_a2,   triangle_8_a2_c, triangle_8_wa2),
    Point(triangle_8_a2_c, triangle_8_a2,   triangle_8_wa2),
    Point(triangle_8_a3,   triangle_8_a3,   triangle_8_wa3),
    Point(triangle_8_a3,   triangle_8_a3_c, triangle_8_wa3),
    Point(triangle_8_a3_c, triangle_8_a3,   triangle_8_wa3),
    Point(triangle_8_b1,   triangle_8_c1,   triangle_8_wb1),
    Point(triangle_8_c1,   triangle_8_b1,   triangle_8_wb1),
    Point(triangle_8_b1,   triangle_8_d1,   triangle_8_wb1),
    Point(triangle_8_d1,   triangle_8_b1,   triangle_8_wb1),
    Point(triangle_8_c1,   triangle_8_d1,   triangle_8_wb1),
    Point(triangle_8_d1,   triangle_8_c1,   triangle_8_wb1),
}};

// Degree 9: 19 points, 1 x S3, 4 x S21, 1 x S111
inline constexpr Precision triangle_9_w0   = 0.04856789814139942;
inline constexpr Precision triangle_9_a1   = 0.18820353561903272;
inline constexpr Precision triangle_9_a1_c = 1.0 - 2.0 * triangle_9_a1;
inline constexpr Precision triangle_9_wa1  = 0.039823869463605124;
inline constexpr Precision triangle_9_a2   = 0.43708959149293664;
inline constexpr Precision triangle_9_a2_c = 1.0 - 2.0 * triangle_9_a2;
inline constexpr Precision triangle_9_wa2  = 0.03891377050238714;
inline constexpr Precision triangle_9_a3   = 0.04472951339445271;
inline constexpr Precision triangle_9_a3_c = 1.0 - 2.0 * triangle_9_a3;
inline constexpr Precision triangle_9_wa3  = 0.012788837829349016;
inline constexpr Precision triangle_9_a4   = 0.4896825191987376;
inline constexpr Precision triangle_9_a4_c = 1.0 - 2.0 * triangle_9_a4;
inline constexpr Precision triangle_9_wa4  = 0.015667350113569536;
inline constexpr Precision triangle_9_b1   = 0.741198598784498;
inline constexpr Precision triangle_9_c1   = 0.036838412054736286;
inline constexpr Precision triangle_9_d1   = 1.0 - triangle_9_b1 - triangle_9_c1;
inline constexpr Precision triangle_9_wb1  = 0.021641769688644688;

inline constexpr std::array<Point, 19> triangle_9{{
    Point(1.0 / 3.0,       1.0 / 3.0,       triangle_9_w0),
    Point(triangle_9_a1,   triangle_9_a1,   triangle_9_wa1),
    Point(triangle_9_a1,   triangle_9_a1_c, triangle_9_wa1),
    Point(triangle_9_a1_c, triangle_9_a1,   triangle_9_wa1),
    Point(triangle_9_a2,   triangle_9_a2,   triangle_9_wa2),
    Point(triangle_9_a2,   triangle_9_a2_c, triangle_9_wa2),
    Point(triangle_9_a2_c, triangle_9_a2,   triangle_9_wa2),
    Point(triangle_9_a3,   triangle_9_a3,   triangle_9_wa3),
    Point(triangle_9_a3,   triangle_9_a3_c, triangle_9_wa3),
    Point(triangle_9_a3_c, triangle_9_a3,   triangle_9_wa3),
    Point(triangle_9_a4,   triangle_9_a4,   triangle_9_wa4),
    Point(triangle_9_a4,   triangle_9_a4_c, triangle_9_wa4),
    Point(triangle_9_a4_c, triangle_9_a4,   triangle_9_wa4),
    Point(triangle_9_b1,   triangle_9_c1,   triangle_9_wb1),
    Point(triangle_9_c1,   triangle_9_b1,   triangle_9_wb1),
    Point(triangle_9_b1,   triangle_9_d1,   triangle_9_wb1),
    Point(triangle_9_d1,   triangle_9_b1,   triangle_9_wb1),
    Point(triangle_9_c1,   triangle_9_d1,   triangle_9_wb1),
    Point(triangle_9_d1,   triangle_9_c1,   triangle_9_wb1),
}};

// Degree 10: 25 points, 1 x S3, 2 x S21, 3 x S111
inline constexpr Precision triangle_10_w0   = 0.04540899519137679;
inline constexpr Precision triangle_10_a1   = 0.4855776333836574;
inline constexpr Precision triangle_10_a1_c = 1.0 - 2.0 * triangle_10_a1;
inline constexpr Precision triangle_10_wa1  = 0.018362978878233353;
inline constexpr Precision triangle_10_a2   = 0.10948157548503705;
inline constexpr Precision triangle_10_a2_c = 1.0 - 2.0 * triangle_10_a2;
inline constexpr Precision triangle_10_wa2  = 0.02266052971776397;
inline constexpr Precision triangle_10_b1   = 0.14170721941487996;
inline constexpr Precision triangle_10_c1   = 0.30793983876412095;
inline constexpr Precision triangle_10_d1   = 1.0 - triangle_10_b1 - triangle_10_c1;
inline constexpr Precision triangle_10_wb1  = 0.03637895842271006;
inline constexpr Precision triangle_10_b2   = 0.025003534762686387;
inline constexpr Precision triangle_10_c2   = 0.2466725606399027;
inline constexpr Precision triangle_10_d2   = 1.0 - triangle_10_b2 - triangle_10_c2;
inline constexpr Precision triangle_10_wb2  = 0.014163621265528743;
inline constexpr Precision triangle_10_b3   = 0.009540815400299458;
inline constexpr Precision triangle_10_c3   = 0.06680325101220026;
inline constexpr Precision triangle_10_d3   = 1.0 - triangle_10_b3 - triangle_10_c3;
inline constexpr Precision triangle_10_wb3  = 0.0047108334818664116;

inline constexpr std::array<Point, 25> triangle_10{{
    Point(1.0 / 3.0,        1.0 / 3.0,        triangle_10_w0),
    Point(triangle_10_a1,   triangle_10_a1,   triangle_10_wa1),
    Point(triangle_10_a1,   triangle_10_a1_c, triangle_10_wa1),
    Point(triangle_10_a1_c, triangle_10_a1,   triangle_10_wa1),
    Point(triangle_10_a2,   triangle_10_a2,   triangle_10_wa2),
    Point(triangle_10_a2,   triangle_10_a2_c, triangle_10_wa2),
    Point(triangle_10_a2_c, triangle_10_a2,   triangle_10_wa2),
    Point(triangle_10_b1,   triangle_10_c1,   triangle_10_wb1),
    Point(triangle_10_c1,   triangle_10_b1,   triangle_10_wb1),
    Point(triangle_10_b1,   triangle_10_d1,   triangle_10_wb1),
    Point(triangle_10_d1,   triangle_10_b1,   triangle_10_wb1),
    Point(triangle_10_c1,   triangle_10_d1,   triangle_10_wb1),
    Point(triangle_10_d1,   triangle_10_c1,   triangle_10_wb1),
    Point(triangle_10_b2,   triangle_10_c2,   triangle_10_wb2),
    Point(triangle_10_c2,   triangle_10_b2,   triangle_10_wb2),
    Point(triangle_10_b2,   triangle_10_d2,   triangle_10_wb2),
    Point(triangle_10_d2,   triangle_10_b2,   triangle_10_wb2),
    Point(triangle_10_c2,   triangle_10_d2,   triangle_10_wb2),
    Point(triangle_10_d2,   triangle_10_c2,   triangle_10_wb2),
    Point(triangle_10_b3,   triangle_10_c3,   triangle_10_wb3),
    Point(triangle_10_c3,   triangle_10_b3,   triangle_10_wb3),
    Point(triangle_10_b3,   triangle_10_d3,   triangle_10_wb3),
    Point(triangle_10_d3,   triangle_10_b3,   triangle_10_wb3),
    Point(triangle_10_c3,   triangle_10_d3,   triangle_10_wb3),
    Point(triangle_10_d3,   triangle_10_c3,   triangle_10_wb3),
}};

} // namespace fem::math::quadrature
