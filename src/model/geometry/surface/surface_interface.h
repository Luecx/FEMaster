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
#include <utility>
#include <memory>
#include <vector>

namespace fem::model {

struct SurfaceInterface {
    using Ptr = std::shared_ptr<SurfaceInterface>;

    using ScalarField = ::fem::ScalarField;
    using VecField    = ::fem::VecField;
    using TenField    = ::fem::TenField;
    using Polygon     = SurfacePolygon<4>;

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

    virtual Precision integrate_scalar_field(const Field& node_coords, const ScalarField& field) const = 0;
    virtual DynamicVector integrate_scalar_shape_vector(
        const Field& node_coords,
        const ScalarField& field) const = 0;
    virtual void integrate_scalar_field(const Field& node_coords, Field& target, const ScalarField& field) const = 0;
    virtual Vec3 integrate_vector_field(const Field& node_coords, const VecField& field) const = 0;
    virtual void integrate_vector_field(const Field& node_coords, Field& target, const VecField& field) const = 0;
    virtual Mat3 integrate_tensor_field(const Field& node_coords, const TenField& field) const = 0;

    // Scalar boundary operators such as convection require the consistent local
    // matrix integral a(x) N N^T dGamma in surface-connectivity ordering.
    virtual DynamicMatrix integrate_scalar_shape_matrix(
        const Field& node_coords,
        const ScalarField& field) const = 0;

    // Nonlinear scalar boundary laws q(T) such as radiation require the local
    // integral N q(T) dGamma and its tangent N N^T q'(T) dGamma at identical
    // quadrature points. T is interpolated from the local nodal values, law
    // returns q(T) and q'(T), and law_degree is the polynomial degree of q.
    virtual void integrate_scalar_nonlinear(
        const Field&                                                     node_coords,
        const DynamicVector&                                             values,
        Index                                                            law_degree,
        const std::function<std::pair<Precision, Precision>(Precision)>& law,
        DynamicVector&                                                   residual,
        DynamicMatrix&                                                   tangent) const = 0;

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
