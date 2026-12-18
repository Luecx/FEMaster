/**
 * @file surface_interface.h
 * @brief Declares the common interface for surface geometry, integration and loading.
 *
 * @author Finn Eggers
 * @date 27.09.2024
 */

#pragma once

#include "../../../core/core.h"
#include "../../../core/types_eig.h"
#include "../../../data/field.h"
#include "../../../math/quadrature.h"
#include "surface_polygon.h"

#include <array>
#include <functional>
#include <memory>
#include <vector>

namespace fem::model {

struct SurfaceInterface {
    using Ptr = std::shared_ptr<SurfaceInterface>;

    using ScalarField      = ::fem::ScalarField;
    using VecField         = ::fem::VecField;
    using TenField         = ::fem::TenField;
    using Polygon          = SurfacePolygon<4>;

    // Scalar field evaluated with the natural coordinates (r, s) and the global
    // position of a quadrature point, e.g. to interpolate nodal values there
    using LocalScalarField = std::function<Precision(const Vec2&, const Vec3&)>;

    const Index n_edges;
    const Index n_nodes;
    const Index n_nodes_per_edge;

    SurfaceInterface(Index edge_count = 0,
                     Index node_count = 0,
                     Index edge_node_count = 0)
        : n_edges(edge_count),
          n_nodes(node_count),
          n_nodes_per_edge(edge_node_count) {}

    virtual ~SurfaceInterface() = default;

    virtual Index* nodes() = 0;
    virtual const Index* nodes() const = 0;
    virtual Ptr copy() const = 0;

    Index* begin() { return nodes(); }
    Index* end() { return nodes() + n_nodes; }
    const Index* begin() const { return nodes(); }
    const Index* end() const { return nodes() + n_nodes; }

    virtual Vec3 local_to_global(const Vec2& local, const Field& node_coords) const = 0;
    virtual Vec2 global_to_local(const Vec3& global, const Field& node_coords, bool clip = false) const = 0;

    virtual Vec3 normal(const Field& node_coords, const Vec2& local) const = 0;
    virtual bool in_bounds(const Vec2& local) const = 0;
    virtual Precision area(const Field& node_coords) const = 0;

    virtual Polygon local_domain_polygon() const = 0;
    virtual DynamicVector shape_function(const Vec2& local) const = 0;
    virtual DynamicMatrix node_coords_natural() const = 0;

    // Polynomial order of the interpolation in natural coordinates
    virtual Index interpolation_order() const = 0;

    virtual Precision integrate_scalar_field(const Field& node_coords, const ScalarField& field) const = 0;
    virtual void integrate_scalar_field(const Field& node_coords, Field& target, const ScalarField& field) const = 0;
    virtual Vec3 integrate_vector_field(const Field& node_coords, const VecField& field) const = 0;
    virtual void integrate_vector_field(const Field& node_coords, Field& target, const VecField& field) const = 0;
    virtual Mat3 integrate_tensor_field(const Field& node_coords, const TenField& field) const = 0;

    // Consistent scalar surface integrals in surface-connectivity ordering,
    //
    //     q_i  = integral_Gamma N_i f dGamma,
    //     M_ij = integral_Gamma f N_i N_j dGamma,
    //
    // used by heat flux, convection and radiation. With a local field the
    // integrand also receives (r, s), and field_degree is the polynomial degree
    // of f in natural coordinates, which selects a quadrature exact for the
    // complete integrand on flat surfaces. Plain fields assume f constant.
    virtual DynamicVector integrate_scalar_shape_vector(
        const Field&            node_coords,
        const ScalarField&      field) const = 0;
    virtual DynamicVector integrate_scalar_shape_vector(
        const Field&            node_coords,
        const LocalScalarField& field,
        Index                   field_degree) const = 0;
    virtual DynamicMatrix integrate_scalar_shape_matrix(
        const Field&            node_coords,
        const ScalarField&      field) const = 0;
    virtual DynamicMatrix integrate_scalar_shape_matrix(
        const Field&            node_coords,
        const LocalScalarField& field,
        Index                   field_degree) const = 0;

    // Consistent nodal forces of surface loads in the configuration given by
    // node_coords. Results use surface-connectivity ordering with the three
    // translational components of each node, f(3 i + d). The optional tangent
    // receives the analytic derivative df/dx with respect to the nodal positions
    // of the same configuration, evaluated with the same quadrature as f.
    //
    // A pressure acts against the unnormalized geometric normal x_,r cross x_,s
    // and therefore follows both the orientation and the area of the surface.
    // A traction is a force per unit area of the supplied configuration; its
    // optional gradient dt/dx accounts for a position-dependent load direction.
    virtual void integrate_pressure(
        const Field&   node_coords,
        Precision      pressure,
        DynamicVector& force,
        DynamicMatrix* tangent) const = 0;
    virtual void integrate_traction(
        const Field&    node_coords,
        const VecField& traction,
        const TenField* traction_gradient,
        DynamicVector&  force,
        DynamicMatrix*  tangent) const = 0;

    virtual void integrate_triangular(
        const Field& node_coords,
        const Polygon& polygon,
        const math::quadrature::Quadrature& scheme,
        const std::function<void(const Vec2&, const Vec3&, Precision)>& integrand) const = 0;
};

} // namespace fem::model
