/**
 * @file surface_shape_matrix.inl
 * @brief Implements shape-product integration of linear and nonlinear scalar boundary laws.
 *
 * Mixed scalar boundary conditions require local operators of the form
 *
 *     M_s = integral_Gamma a(x) N N^T dGamma,
 *
 * and nonlinear boundary laws q(T) additionally require
 *
 *     g = integral_Gamma N q(T) dGamma,   J = integral_Gamma N N^T q'(T) dGamma.
 *
 * These products have a higher polynomial order than the ordinary surface-load
 * integrands. A scalar law of degree k on a surface interpolated with order p
 * yields integrands of degree (k + 1) p in natural coordinates. The matching
 * rule is taken from the central quadrature registry instead of changing the
 * established quadrature used by pressure, traction and area integration.
 *
 * @see Surface
 * @see SurfaceInterface::integrate_scalar_shape_matrix
 * @see SurfaceInterface::integrate_scalar_nonlinear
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
 * @brief Integrates a scalar-weighted consistent surface shape matrix.
 *
 * The product `N_i N_j` has degree 2 p, which is quadratic for linear three-
 * and four-node surfaces and quartic for quadratic six- and eight-node
 * surfaces. At every point the physical area measure is
 *
 *     dGamma = ||x_,r cross x_,s|| w_q,
 *
 * and the local contribution is
 *
 *     a(x_q) N(x_q) N(x_q)^T dGamma.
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
    // Gather physical geometry once for all quadrature points
    const auto coordinates = node_coords_global(node_coords);

    // N_i N_j has twice the interpolation order
    const auto& scheme = exact_integration_scheme(2 * interpolation_order);

    StaticMatrix<N, N> matrix = StaticMatrix<N, N>::Zero();

    // Integrate a(x) N N^T over the complete physical surface
    for (Index ip = 0; ip < scheme.count(); ++ip) {
        const auto point = scheme.get_point(ip);

        const StaticMatrix<N, 1> shape    = shape_function(point.r, point.s);
        const auto               jac      = jacobian(coordinates, point.r, point.s);
        const auto               position = interpolate(coordinates, point.r, point.s);

        const Precision weighted_area =
            jac.col(0).cross(jac.col(1)).norm() * point.w;
        const Precision value = field(position);

        matrix.noalias() += value * weighted_area * (shape * shape.transpose());
    }

    return matrix;
}

/**
 * @brief Integrates a nonlinear scalar boundary law and its consistent tangent.
 *
 * The scalar T is interpolated from the local nodal values, T = N^T T_e. The
 * law returns the outward flux q(T) and its derivative q'(T). Residual and
 * tangent are integrated at identical quadrature points,
 *
 *     g_i  = sum_q N_i(x_q) q(T_q) dGamma_q,
 *     J_ij = sum_q N_i(x_q) N_j(x_q) q'(T_q) dGamma_q,
 *
 * so that J is the exact derivative of the discrete g. If q is a polynomial
 * of degree k, both integrands have degree
 *
 *     p + k p = (k + 1) p
 *
 * in natural coordinates, e.g. 5 for linear and 10 for quadratic surfaces
 * under Stefan-Boltzmann radiation (k = 4). The corresponding registered rule
 * is exact on flat faces with constant area measure; curved or distorted faces
 * retain the usual numerical approximation of ||x_,r cross x_,s||.
 *
 * @param node_coords Global nodal coordinates defining the physical surface.
 * @param values      Local nodal values T_e in surface-connectivity ordering.
 * @param law_degree  Polynomial degree k of the boundary law.
 * @param law         Callable returning q(T) and q'(T).
 * @param residual    Receives the local vector g.
 * @param tangent     Receives the local matrix J.
 */
template<Index N>
void Surface<N>::integrate_scalar_nonlinear(
    const Field&                                                     node_coords,
    const DynamicVector&                                             values,
    Index                                                            law_degree,
    const std::function<std::pair<Precision, Precision>(Precision)>& law,
    DynamicVector&                                                   residual,
    DynamicMatrix&                                                   tangent
) const {
    // Validate the local nodal values and the law degree
    logging::error(values.size() == N,
        "Nonlinear surface law requires ", N, " nodal values, got ", values.size());
    logging::error(law_degree >= 0,
        "Nonlinear surface law requires a non-negative polynomial degree");

    // Gather physical geometry once for all quadrature points
    const auto coordinates = node_coords_global(node_coords);

    // N_i q(T) and N_i N_j q'(T) both have degree (k + 1) p
    const auto& scheme = exact_integration_scheme((law_degree + 1) * interpolation_order);

    StaticMatrix<N, 1> local_residual = StaticMatrix<N, 1>::Zero();
    StaticMatrix<N, N> local_tangent  = StaticMatrix<N, N>::Zero();

    // Integrate N q(T) and N N^T q'(T) over the complete physical surface
    for (Index ip = 0; ip < scheme.count(); ++ip) {
        const auto point = scheme.get_point(ip);

        const StaticMatrix<N, 1> shape = shape_function(point.r, point.s);
        const auto               jac   = jacobian(coordinates, point.r, point.s);

        const Precision weighted_area =
            jac.col(0).cross(jac.col(1)).norm() * point.w;

        // Interpolate T at the quadrature point and evaluate the law
        const Precision value              = shape.dot(values);
        const auto      [flux, derivative] = law(value);

        local_residual.noalias() += flux       * weighted_area * shape;
        local_tangent .noalias() += derivative * weighted_area * (shape * shape.transpose());
    }

    residual = local_residual;
    tangent  = local_tangent;
}

} // namespace fem::model
