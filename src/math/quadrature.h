/**
 * @file quadrature.h
 * @brief Declares Gauss-type quadrature schemes used throughout the solver.
 *
 * The API exposes compile-time registered integration schemes for various
 * isoparametric domains (lines, triangles, quads, tetrahedra, etc.) and
 * supplies convenience routines to execute numerical integration.
 *
 * @see src/math/quadrature.cpp
 * @see src/math/quadrature_iso_tri.cpp
 * @see src/math/quadrature_iso_hex.cpp
 */

#pragma once

#include "../core/assert.h"
#include "../core/types_eig.h"
#include "csqrt.h"

#include <array>
#include <functional>
#include <iterator>
#include <map>
#include <ostream>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

namespace fem {
namespace math {
namespace quadrature {

/**
 * @enum Order
 * @brief Enumerates polynomial orders supported by the quadrature collection.
 */
enum Order {
    ORDER_CONSTANT        = 0,
    ORDER_LINEAR          = 1,
    ORDER_QUADRATIC       = 2,
    ORDER_CUBIC           = 3,
    ORDER_QUARTIC         = 4,
    ORDER_QUINTIC         = 5,
    ORDER_SEXTIC          = 6,
    ORDER_SEPTIC          = 7,
    ORDER_OCTIC           = 8,
    ORDER_NONIC           = 9,
    ORDER_DECIC           = 10,
    ORDER_SUPER_LINEAR    = 1,
    ORDER_SUPER_QUADRATIC = 2,
};

/**
 * @enum Domain
 * @brief Enumerates reference domains covered by the integration schemes.
 */
enum Domain {
    DOMAIN_ISO_TRI = 1,
    DOMAIN_ISO_QUAD = 2,
    DOMAIN_ISO_HEX = 3,
    DOMAIN_ISO_TET = 4,
    DOMAIN_ISO_WEDGE = 5,
    DOMAIN_ISO_LINE_A = 6,
    DOMAIN_ISO_LINE_B = 7,
    DOMAIN_ISO_PYRAMID = 8,
};

/**
 * @struct Point
 * @brief Represents a quadrature point with coordinates and weight.
 */
struct Point {
    Precision r{0}; ///< First isoparametric coordinate.
    Precision s{0}; ///< Second isoparametric coordinate.
    Precision t{0}; ///< Third isoparametric coordinate.
    Precision w{0}; ///< Quadrature weight.

    /// Default constructor.
    constexpr Point() = default;

    /// Constructs a point with fully specified coordinates and weight.
    constexpr Point(Precision r_in, Precision s_in, Precision t_in, Precision w_in)
        : r(r_in), s(s_in), t(t_in), w(w_in) {}

    /// Constructs a point for 2D schemes (implicitly `t = 0`).
    constexpr Point(Precision r_in, Precision s_in, Precision w_in)
        : r(r_in), s(s_in), t(0), w(w_in) {}

    /// Constructs a point for 1D schemes (implicitly `s = t = 0`).
    constexpr Point(Precision r_in, Precision w_in)
        : r(r_in), s(0), t(0), w(w_in) {}

    /// Applies the quadrature weight to the provided function value.
    template<typename T>
    constexpr T operator()(const std::function<T(Precision, Precision, Precision)>& func) const {
        return func(r, s, t) * w;
    }

    /// Streams the coordinates and weight to an output stream.
    friend std::ostream& operator<<(std::ostream& os, const Point& point) {
        os << "r: " << point.r << " s: " << point.s << " t: " << point.t << " w: " << point.w;
        return os;
    }
};

/**
 * @struct Scheme
 * @brief Bundles all points belonging to a domain/order combination.
 */
struct Scheme {
    Domain domain{DOMAIN_ISO_TRI}; ///< Reference domain of the scheme.
    Order order{ORDER_CONSTANT};   ///< Supported polynomial order.
    std::vector<Point> points{};   ///< Quadrature points and weights.

    Scheme() = default;
    Scheme(Domain domain_in, Order order_in, std::vector<Point> points_in)
        : domain(domain_in), order(order_in), points(std::move(points_in)) {}

    // Tensor product of a base rule with a line rule placed on the given axis
    // (1 = s, 2 = t). Base points vary fastest.
    template<typename Base, typename Line>
    static std::vector<Point> extrude(const Base& base, const Line& line, Index axis);

    // Line rule on [-1, 1] mapped onto [0, 1]
    template<typename Line>
    static std::vector<Point> to_unit_interval(const Line& line);
};

/**
 * @brief Builds the tensor product of a base rule and a line rule.
 *
 * Every base point is combined with every line point. The line coordinate is
 * written into the given axis of the base point and the weights multiply,
 *
 *     x_(i + n_b j) = (x_i^base, xi_j),   w_(i + n_b j) = w_i^base w_j.
 *
 * Base points vary fastest, so extruding a line rule twice yields r fastest,
 * then s, then t. Quadrilateral, hexahedron and wedge schemes are built this
 * way from the Gauss-Legendre and triangle rules.
 *
 * @param base Base rule, a line rule along r or a rule in the (r, s) plane.
 * @param line Line rule on [-1, 1] supplying the new coordinate.
 * @param axis Axis receiving the line coordinate, 1 for s and 2 for t.
 * @return Points of the product rule.
 */
template<typename Base, typename Line>
std::vector<Point> Scheme::extrude(const Base& base, const Line& line, Index axis) {
    std::vector<Point> result;
    result.reserve(std::size(base) * std::size(line));

    // Outer loop over the new axis keeps the base points fastest
    for (const Point& outer : line) {
        for (const Point& inner : base) {
            Point point = inner;
            if (axis == 1) point.s = outer.r;
            else           point.t = outer.r;
            point.w = inner.w * outer.w;
            result.push_back(point);
        }
    }
    return result;
}

/**
 * @brief Maps a line rule from [-1, 1] onto [0, 1].
 *
 * The affine map r' = (1 + r) / 2 has the Jacobian 1/2, so
 *
 *     r'_i = (1 + r_i) / 2,   w'_i = w_i / 2.
 *
 * @param line Line rule on [-1, 1].
 * @return Points of the mapped rule.
 */
template<typename Line>
std::vector<Point> Scheme::to_unit_interval(const Line& line) {
    std::vector<Point> result;
    result.reserve(std::size(line));

    // Shift and scale every node, scale every weight by the Jacobian
    for (const Point& point : line) {
        result.emplace_back((1.0 + point.r) / 2.0, point.w / 2.0);
    }
    return result;
}

/// Alias for the key type that indexes all schemes.
using SchemeKey = std::tuple<Domain, Order>;

/// Registry type used to store all known quadrature schemes.
using SchemeRegistry = std::map<SchemeKey, Scheme>;

/// Returns the process-wide quadrature registry, initializing it on first use.
SchemeRegistry& quadrature_scheme_registry();

/// Inserts or replaces a scheme in the registry.
void register_scheme(Domain domain, Order order, std::vector<Point> points);

/**
 * @brief Helper that executes a callable at static initialisation time.
 */
struct Executor {
    explicit Executor(std::function<void()> f) {
        f();
    }
};

/// Registers a scheme by directly passing the point list to the constructor.
#define REGISTER_SCHEME_IN_PLACE(domain_, order_, ...) \
    static ::fem::math::quadrature::Executor executor_##domain_##order_([]() { \
        ::fem::math::quadrature::register_scheme( \
            domain_, \
            order_, \
            std::vector<::fem::math::quadrature::Point>{__VA_ARGS__}); \
    })

/// Registers a scheme from any range of points, e.g. an array or a built vector.
#define REGISTER_SCHEME(domain_, order_, points_) \
    static ::fem::math::quadrature::Executor executor_##domain_##order_([]() { \
        const auto& points = points_; \
        ::fem::math::quadrature::register_scheme( \
            domain_, \
            order_, \
            std::vector<::fem::math::quadrature::Point>(std::begin(points), std::end(points))); \
    })

/**
 * @class Quadrature
 * @brief Provides access to a registered quadrature scheme.
 */
struct Quadrature {
private:
    Domain domain; ///< Domain associated with the instance.
    Order order;   ///< Order associated with the instance.
    Scheme scheme; ///< Cached scheme retrieved from the registry.

public:
    /**
     * @brief Constructs a quadrature instance for the specified domain/order pair.
     */
    Quadrature(Domain d, Order o);

    /**
     * @brief Integrates a callable using all points of the scheme.
     *
     * @tparam F Integrand functor type.
     * @tparam T Result type inferred from the callable.
     */
    template<typename F, typename T = std::invoke_result_t<F, Precision, Precision, Precision>>
    T integrate(const F& func) const {
        T res = T();
        if constexpr (!std::is_arithmetic_v<T>) {
            res.setZero();
        }
        for (Index i = 0; i < count(); ++i) {
            res += get_point(i)(func);
        }
        return res;
    }

    /// Returns the `n`-th quadrature point.
    Point get_point(Index n) const;

    /// Returns the number of quadrature points in the scheme.
    Index count() const;
};
} // namespace quadrature
} // namespace math
} // namespace fem
