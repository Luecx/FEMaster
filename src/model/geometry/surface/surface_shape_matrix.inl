/**
 * @file surface_shape_matrix.inl
 * @brief Implements exact surface quadrature selection and scalar shape-matrix integration.
 *
 * Mixed scalar boundary conditions require local operators of the form
 *
 *     M_s = integral_Gamma f N N^T dGamma.
 *
 * Products of interpolation functions have a higher polynomial order than the
 * ordinary surface-load integrands. A field of degree d on a surface
 * interpolated with order p yields an integrand of degree d + 2p in natural
 * coordinates. The matching rule is taken from the central quadrature registry
 * instead of changing the established quadrature used by pressure, traction
 * and area integration.
 *
 * @see Surface
 * @see SurfaceInterface::integrate_scalar_shape_matrix
 *
 * @author Finn Eggers
 * @date 18.09.2026
 */

#pragma once

#include "surface.h"
#include "../../../core/logging.h"

#include <vector>

namespace fem::model {

/**
 * @brief Returns the registered surface quadrature for a given polynomial degree.
 *
 * Triangular surfaces use the triangle rules, quadrilateral surfaces the
 * tensor-product Gauss rules. The returned scheme integrates every polynomial
 * of the requested degree in natural coordinates exactly; for quadrilaterals
 * the degree applies to each direction separately. All schemes of a surface
 * type are retrieved once from the registry and cached.
 *
 * @param degree Polynomial degree of the integrand in natural coordinates.
 * @return Quadrature exact for the requested degree.
 */
template<Index N>
const math::quadrature::Quadrature& Surface<N>::exact_integration_scheme(Index degree) const {
    // Only registered orders can be served
    logging::error(degree >= 0 && degree <= math::quadrature::ORDER_DECIC,
        "Surface quadrature of degree ", degree, " is not registered");

    // Retrieve all registered schemes of this reference domain once
    static const std::vector<math::quadrature::Quadrature> schemes = []() {
        const auto domain = (N == 3 || N == 6)
            ? math::quadrature::DOMAIN_ISO_TRI
            : math::quadrature::DOMAIN_ISO_QUAD;

        std::vector<math::quadrature::Quadrature> result;
        for (Index order = 0; order <= math::quadrature::ORDER_DECIC; ++order) {
            result.emplace_back(domain, static_cast<math::quadrature::Order>(order));
        }
        return result;
    }();

    return schemes[degree];
}

/**
 * @brief Integrates a position-dependent scalar-weighted shape matrix.
 *
 * Forwards to the local-field overload with a field of degree zero, which
 * integrates the product N_i N_j of degree 2p exactly on flat faces.
 *
 * @param node_coords Global nodal coordinates defining the physical surface.
 * @param field       Scalar coefficient evaluated at global quadrature positions.
 * @return Dense local matrix in surface-connectivity ordering.
 */
template<Index N>
DynamicMatrix Surface<N>::integrate_scalar_shape_matrix(
    const Field&       node_coords,
    const ScalarField& field
) const {
    return integrate_scalar_shape_matrix(node_coords, [&](const Vec2&, const Vec3& x) { return field(x); }, 0);
}

/**
 * @brief Integrates a local scalar-weighted consistent surface shape matrix.
 *
 * At every quadrature point the physical area measure is
 *
 *     dGamma = ||x_,r cross x_,s|| w_q,
 *
 * and the local contribution is
 *
 *     f(r_q, s_q, x_q) N(r_q, s_q) N(r_q, s_q)^T dGamma.
 *
 * The field receives the natural coordinates and the global position of every
 * quadrature point, so it may interpolate nodal values there. If f has degree
 * d in natural coordinates, the integrand has degree d + 2p, e.g. 2p for a
 * constant film coefficient, and the registered scheme of that degree
 * integrates it exactly on flat faces.
 *
 * @param node_coords  Global nodal coordinates defining the physical surface.
 * @param field        Scalar coefficient evaluated at natural coordinates and global positions.
 * @param field_degree Polynomial degree d of the field in natural coordinates.
 * @return Dense local matrix in surface-connectivity ordering.
 */
template<Index N>
DynamicMatrix Surface<N>::integrate_scalar_shape_matrix(
    const Field&            node_coords,
    const LocalScalarField& field,
    Index                   field_degree
) const {
    // Gather physical geometry once for all quadrature points
    const auto coordinates = node_coords_global(node_coords);

    // f N_i N_j has degree d + 2p
    const auto& scheme = exact_integration_scheme(field_degree + 2 * interpolation_order());

    StaticMatrix<N, N> matrix = StaticMatrix<N, N>::Zero();

    // Integrate f N N^T over the complete physical surface
    for (Index ip = 0; ip < scheme.count(); ++ip) {
        const auto point = scheme.get_point(ip);
        const Vec2 local(point.r, point.s);

        const StaticMatrix<N, 1> shape    = shape_function(point.r, point.s);
        const auto               jac      = jacobian(coordinates, point.r, point.s);
        const auto               position = interpolate(coordinates, point.r, point.s);

        const Precision weighted_area =
            jac.col(0).cross(jac.col(1)).norm() * point.w;
        const Precision value = field(local, position);

        matrix.noalias() += value * weighted_area * (shape * shape.transpose());
    }

    return matrix;
}

} // namespace fem::model
