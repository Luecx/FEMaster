/**
 * @file gebt.cpp
 * @brief Implements the family of geometrically exact beams.
 *
 * The formulation follows Simo-Reissner beam theory with exact finite
 * rotations. Translation and shear strains are evaluated at the section shear
 * point. The rotation field uses the Crisfield-Jelenic interpolation: nodal
 * frames are expressed relative to one reference node, their rotation vectors
 * phi_a are interpolated and mapped back onto SO(3),
 *
 *     phi_a = Log(D_r^T D_a),   phi = sum_a N_a phi_a,   D = D_r Exp(phi).
 *
 * The relative rotations are invariant under superposed rigid-body motions,
 * and so are the strain measures
 *
 *     Gamma = D^T x'           = Exp(phi)^T D_r^T x',
 *     K     = axial(D^T D')    = J_r(phi) phi'.
 *
 * Strains are the differences to the same measures of the reference
 * configuration. Force and tangent are the exact first and second derivatives
 * of the resulting strain energy.
 *
 * @see gebt.h
 *
 * @author Finn Eggers
 * @date 22.12.2026
 */

#include "gebt.h"

#include "../../core/logging.h"
#include "../../math/extrapolate.h"
#include "../../math/pi.h"
#include "../../math/so3.h"
#include "../../math/vec_util.h"
#include "../../section/profile.h"

#include <memory>

#include <Eigen/LU>

namespace fem::model {

/**
 * @brief Constructs a beam from its identifier and ordered connectivity.
 *
 * @param elem_id     Element identifier.
 * @param node_ids_in Node identifiers, consecutive along the beam.
 */
template<Index N>
GEBT<N>::GEBT(Index elem_id, std::array<Index, N> node_ids_in)
    : BeamElement<N>(elem_id, node_ids_in) {}

/**
 * @brief Copies the persistent element topology.
 *
 * @return New element with the same identifier and connectivity.
 */
template<Index N>
ElementPtr GEBT<N>::copy() const {
    return std::make_shared<GEBT<N>>(this->elem_id, this->node_ids);
}

/**
 * @brief Returns the input name of the element.
 *
 * B31 and B32 follow the Abaqus names. The name B33 belongs to the cubic
 * Euler-Bernoulli beam, so the cubic member of this family is called GEBT4.
 *
 * @return Element type name.
 */
template<Index N>
std::string GEBT<N>::type_name() const {
    if constexpr (N == 2) return "B31";
    if constexpr (N == 3) return "B32";
    return "GEBT4";
}

/**
 * @brief Creates the line geometry through the beam nodes.
 *
 * @param line_id Unused, a beam consists of one line.
 * @return Line geometry of matching degree.
 */
template<Index N>
LinePtr GEBT<N>::line(Index line_id) {
    (void) line_id;
    return std::make_shared<LineType>(line_nodes());
}

/**
 * @brief Returns the quadrature used for the strain energy.
 *
 * The rule has N - 1 Gauss points and integrates degree 2 N - 3 exactly.
 *
 * @return Shared quadrature rule on [-1, 1].
 */
template<Index N>
const math::quadrature::Quadrature& GEBT<N>::strain_scheme() {
    using namespace math::quadrature;

    static const Quadrature scheme(DOMAIN_ISO_LINE_A, static_cast<Order>(2 * N - 3));
    return scheme;
}

/**
 * @brief Returns the quadrature used for mass and distributed fields.
 *
 * The rule has N Gauss points and covers the degree 2 (N - 1) of the
 * shape-function products.
 *
 * @return Shared quadrature rule on [-1, 1].
 */
template<Index N>
const math::quadrature::Quadrature& GEBT<N>::volume_scheme() {
    using namespace math::quadrature;

    static const Quadrature scheme(DOMAIN_ISO_LINE_A, static_cast<Order>(2 * N - 2));
    return scheme;
}

/**
 * @brief Returns the natural coordinate of a node.
 *
 * @param node Element node index, ascending along the beam.
 * @return Natural coordinate r_a = -1 + 2 a / (N - 1).
 */
template<Index N>
Precision GEBT<N>::node_coordinate(Index node) {
    return Precision(-1) + Precision(2 * node) / Precision(N - 1);
}

/**
 * @brief Converts the connectivity to the node order of the line geometry.
 *
 * Beams number their nodes along the axis. Line geometries list both endpoints
 * first and the interior nodes afterwards.
 *
 * @return Node identifiers in line order.
 */
template<Index N>
std::array<Index, N> GEBT<N>::line_nodes() const {
    std::array<Index, N> nodes;

    // Endpoints first, interior nodes ascending
    nodes[0] = this->node_ids[0];
    nodes[1] = this->node_ids[N - 1];
    for (Index node = 1; node < N - 1; ++node) {
        nodes[node + 1] = this->node_ids[node];
    }
    return nodes;
}

/**
 * @brief Evaluates the shape functions in element node order.
 *
 * @param r Natural coordinate.
 * @return Shape-function values N_a(r).
 */
template<Index N>
typename GEBT<N>::VecN GEBT<N>::shape_function(Precision r) const {
    const VecN values = LineType(line_nodes())._shape_function(r);

    // Move the last endpoint behind the interior nodes
    VecN result;
    result(0)     = values(0);
    result(N - 1) = values(1);
    for (Index node = 1; node < N - 1; ++node) {
        result(node) = values(node + 1);
    }
    return result;
}

/**
 * @brief Evaluates the natural shape-function derivatives in element node order.
 *
 * @param r Natural coordinate.
 * @return Derivatives dN_a / dr.
 */
template<Index N>
typename GEBT<N>::VecN GEBT<N>::shape_derivative(Precision r) const {
    const VecN values = LineType(line_nodes()).shape_derivative(r);

    // Move the last endpoint behind the interior nodes
    VecN result;
    result(0)     = values(0);
    result(N - 1) = values(1);
    for (Index node = 1; node < N - 1; ++node) {
        result(node) = values(node + 1);
    }
    return result;
}

/**
 * @brief Gathers the undeformed nodal positions.
 *
 * @return One reference position per row.
 */
template<Index N>
typename GEBT<N>::MatN3 GEBT<N>::node_positions_reference() const {
    logging::error(this->_model_data != nullptr && this->_model_data->positions_reference != nullptr,
        "GEBT: reference positions are not initialized for element ", this->label());

    MatN3 positions;
    for (Index node = 0; node < N; ++node) {
        positions.row(node) = this->_model_data->positions_reference->row_vec3(this->node_ids[node]).transpose();
    }
    return positions;
}

/**
 * @brief Builds the section frame of the reference configuration.
 *
 * The first axis is the tangent of the reference line, the second axis is the
 * section direction n1 projected onto the cross-section:
 *
 *     e1 = X_,r / |X_,r|,   e3 = e1 x n1 / |e1 x n1|,   e2 = e3 x e1.
 *
 * @param r Natural coordinate.
 * @return Orthonormal frame [e1, e2, e3] in global components.
 */
template<Index N>
Mat3 GEBT<N>::reference_frame(Precision r) {
    // Tangent and section direction before normalization
    const Vec3 tangent = node_positions_reference().transpose() * shape_derivative(r);
    logging::error(tangent.norm() > Precision(0),
        "GEBT: degenerate reference geometry in element ", this->label());

    const Vec3 e1    = tangent.normalized();
    const Vec3 cross = e1.cross(this->orientation_direction());
    logging::error(cross.norm() > Precision(1e-12),
        "GEBT: beam orientation is parallel to the reference axis in element ", this->label());

    // Orthonormal completion
    const Vec3 e3 = cross.normalized();
    const Vec3 e2 = e3.cross(e1);

    Mat3 frame;
    frame.col(0) = e1;
    frame.col(1) = e2;
    frame.col(2) = e3;
    return frame;
}

/**
 * @brief Evaluates the interpolation data at all points of a quadrature rule.
 *
 * With the reference Jacobian J = |X_,r| the arc-length derivatives and the
 * integration weights are
 *
 *     N_a' = N_a,r / J,   w_s = w_r J.
 *
 * @param scheme Quadrature rule on [-1, 1].
 * @return Reference data in quadrature order.
 */
template<Index N>
std::vector<typename GEBT<N>::ReferencePoint> GEBT<N>::reference_points(
    const math::quadrature::Quadrature& scheme
) const {
    const MatN3 positions = node_positions_reference();

    std::vector<ReferencePoint> points(static_cast<std::size_t>(scheme.count()));
    for (Index ip = 0; ip < scheme.count(); ++ip) {
        const auto      quadrature_point = scheme.get_point(ip);
        const VecN      derivative       = shape_derivative(quadrature_point.r);
        const Precision jacobian         = (positions.transpose() * derivative).norm();
        logging::error(jacobian > Precision(0),
            "GEBT: degenerate reference geometry in element ", this->label());

        // Scale natural quantities to the reference arc length
        ReferencePoint& point  = points[ip];
        point.r                = quadrature_point.r;
        point.weight           = quadrature_point.w * jacobian;
        point.shape            = shape_function(quadrature_point.r);
        point.shape_derivative = derivative / jacobian;
        point.position         = positions.transpose() * point.shape;
    }
    return points;
}

/**
 * @brief Returns the vector from the nodal reference line to the shear point.
 *
 * @return Offset in the section frame.
 */
template<Index N>
Vec3 GEBT<N>::shear_point_offset() {
    const Profile* profile = this->get_profile();
    return Vec3(
        Precision(0),
        profile->offset_y_ - profile->reference_y_,
        profile->offset_z_ - profile->reference_z_
    );
}

/**
 * @brief Gathers the total nodal displacements and rotation vectors.
 *
 * @param displacement Nodal displacement field; null denotes zero.
 * @return Element vector in node-major order.
 */
template<Index N>
typename GEBT<N>::Vec6N GEBT<N>::element_displacement(const Field* displacement) const {
    Vec6N q = Vec6N::Zero();
    if (!displacement) return q;

    logging::error(displacement->domain == FieldDomain::NODE,
        "GEBT: displacement field must use NODE domain");
    logging::error(displacement->components() >= dofs_per_node,
        "GEBT: displacement field requires six components");

    for (Index node = 0; node < N; ++node) {
        q.template segment<6>(node * dofs_per_node) = displacement->row_vec6(this->node_ids[node]);
    }
    return q;
}

/**
 * @brief Evaluates the strain measures and their first derivatives.
 *
 * The nodal shear points follow from the nodal frames D_a = R(theta_a) D_a^ref
 * and the section offset o,
 *
 *     x_a = X_a + u_a + D_a o.
 *
 * With S = D_r^T D_a and the body-fixed increment eta = axial(S^T dS) the
 * relative rotation vectors vary as
 *
 *     d phi_a = J_r(phi_a)^-1 eta.
 *
 * At an integration point the measures depend only on the nine local variables
 * z = [phi, phi', p] with p = D_r^T x':
 *
 *     Gamma = Exp(phi)^T p,   K = J_r(phi) phi'.
 *
 * Their derivatives are therefore formed as B = (dE/dz) (dz/dq).
 *
 * @param q      Total element displacement vector.
 * @param with_B Whether first derivatives are required.
 * @param with_G Whether second derivatives of the nodal frames are required.
 * @return Kinematic state at all strain integration points.
 */
template<Index N>
typename GEBT<N>::Kinematics GEBT<N>::kinematics(const Vec6N& q, bool with_B, bool with_G) {
    const MatN3 positions = node_positions_reference();
    const Vec3  offset    = shear_point_offset();

    Kinematics          state;
    std::array<Vec3, N> x;

    // Current nodal frames and shear points
    for (Index node = 0; node < N; ++node) {
        const Vec3 u         = q.template segment<3>(node * dofs_per_node);
        const Vec3 theta     = q.template segment<3>(node * dofs_per_node + 3);
        const Mat3 reference = reference_frame(node_coordinate(node));

        Frame& frame = state.frames[node];
        if (with_G) {
            math::so3::rotation_matrix_second_derivatives(theta, frame.value, frame.d1, frame.d2);
        } else if (with_B) {
            math::so3::rotation_matrix_first_derivatives(theta, frame.value, frame.d1);
        } else {
            frame.value = math::so3::rotation_matrix(theta);
        }

        // Rotate the reference frame, D = R D_ref, including all derivatives
        frame.value = (frame.value * reference).eval();
        for (Index i = 0; with_B && i < 3; ++i) {
            frame.d1[i] = (frame.d1[i] * reference).eval();
            for (Index j = 0; with_G && j < 3; ++j) {
                frame.d2[i][j] = (frame.d2[i][j] * reference).eval();
            }
        }
        x[node] = positions.row(node).transpose() + u + frame.value * offset;
    }

    // Rotations relative to the reference node; the reference node itself has none
    const Frame&    frame_r = state.frames[reference_node];
    constexpr Index theta_r = reference_node * dofs_per_node + 3;

    for (Index node = 0; node < N; ++node) {
        if (node == reference_node) continue;

        const Frame&      frame_a  = state.frames[node];
        const Mat3        S        = frame_r.value.transpose() * frame_a.value;
        const Index       theta_a  = node * dofs_per_node + 3;
        RelativeRotation& relative = state.relative[node];

        relative.value = math::so3::rotation_vector(S);
        logging::error(relative.value.norm() < math::pi - Precision(1e-7),
            "GEBT: relative nodal rotation is too close to 180 degrees in element ", this->label());

        if (!with_B) continue;

        // eta = axial(S^T dS) for rotations of the reference node and of this node
        for (Index i = 0; i < 3; ++i) {
            relative.increment_B.col(theta_r + i) =
                math::vee(S.transpose() * frame_r.d1[i].transpose() * frame_a.value);
            relative.increment_B.col(theta_a + i) =
                math::vee(S.transpose() * frame_r.value.transpose() * frame_a.d1[i]);
        }
        relative.B = math::so3::right_jacobian(relative.value).inverse() * relative.increment_B;
    }

    // Strain measures at the integration points
    for (const ReferencePoint& reference : reference_points(strain_scheme())) {
        PointKinematics point;
        point.reference = reference;

        // Interpolate relative rotations and the shear-point line
        for (Index node = 0; node < N; ++node) {
            point.rotation            += reference.shape(node)            * state.relative[node].value;
            point.rotation_derivative += reference.shape_derivative(node) * state.relative[node].value;
            point.tangent             += reference.shape_derivative(node) * x[node];
        }
        point.tangent_local = frame_r.value.transpose() * point.tangent;

        // Rotation Y = Exp(phi) and right Jacobian J_r at the point
        Mat3                Y;
        Mat3                J;
        std::array<Mat3, 3> dY;
        std::array<Mat3, 3> dJ;
        math::so3::rotation_matrix_first_derivatives(point.rotation, Y, dY);
        math::so3::right_jacobian_first_derivatives (point.rotation, J, dJ);

        point.measure.template head<3>() = Y.transpose() * point.tangent_local;
        point.measure.template tail<3>() = J * point.rotation_derivative;

        if (with_B) {
            // dz/dq: rotation vector, its derivative and the global tangent
            for (Index node = 0; node < N; ++node) {
                const Precision shape            = reference.shape(node);
                const Precision shape_derivative = reference.shape_derivative(node);
                const Index     u_a              = node * dofs_per_node;

                point.local_B.template middleRows<3>(0) += shape            * state.relative[node].B;
                point.local_B.template middleRows<3>(3) += shape_derivative * state.relative[node].B;

                point.tangent_B.template middleCols<3>(u_a) = shape_derivative * Mat3::Identity();
                for (Index i = 0; i < 3; ++i) {
                    point.tangent_B.col(u_a + 3 + i) = shape_derivative * (state.frames[node].d1[i] * offset);
                }
            }

            // dp = D_r^T dx' + dD_r^T x'
            point.local_B.template middleRows<3>(6) = frame_r.value.transpose() * point.tangent_B;
            for (Index i = 0; i < 3; ++i) {
                point.local_B.template block<3, 1>(6, theta_r + i) += frame_r.d1[i].transpose() * point.tangent;
            }

            // dE/dz of [Gamma, K]
            Mat6x9 E = Mat6x9::Zero();
            for (Index i = 0; i < 3; ++i) {
                E.template block<3, 1>(0, i) = dY[i].transpose() * point.tangent_local;
                E.template block<3, 1>(3, i) = dJ[i] * point.rotation_derivative;
            }
            E.template block<3, 3>(0, 6) = Y.transpose();
            E.template block<3, 3>(3, 3) = J;

            point.B = E * point.local_B;
        }

        state.points.push_back(point);
    }
    return state;
}

/**
 * @brief Evaluates the generalized strains relative to the reference state.
 *
 * Subtracting the measures of the undeformed element removes the initial
 * curvature and any interpolation error of the reference geometry:
 *
 *     [Gamma, K]_strain = [Gamma, K](q) - [Gamma, K](0).
 *
 * @param state Kinematic state.
 * @return Generalized strain at every integration point.
 */
template<Index N>
typename GEBT<N>::Strains GEBT<N>::strains(const Kinematics& state) {
    const Kinematics reference = kinematics(Vec6N::Zero(), false, false);

    Strains result;
    for (std::size_t ip = 0; ip < state.points.size(); ++ip) {
        result.emplace_back(Vec6(state.points[ip].measure - reference.points[ip].measure));
    }
    return result;
}

/**
 * @brief Builds the linear elastic section stiffness about the shear point.
 *
 * With d = SMP - SP the strain of the centroid couples extension and bending
 * through S. The section stiffness reads
 *
 *     C = [ A       A S           ]
 *         [ S^T A   D + S^T A S   ].
 *
 * @return Stiffness between [Gamma, K] and [n, m].
 */
template<Index N>
Mat6 GEBT<N>::constitutive_matrix() {
    const auto* profile = this->get_profile();
    const auto* elastic = this->get_elasticity();

    // Section stiffnesses
    const Precision EA   = elastic->youngs * profile->area_;
    const Precision GAy  = elastic->shear  * profile->shear_area_y_;
    const Precision GAz  = elastic->shear  * profile->shear_area_z_;
    const Precision GJ   = elastic->shear  * profile->torsion_inertia_;
    const Precision EIy  = elastic->youngs * profile->inertia_y_;
    const Precision EIz  = elastic->youngs * profile->inertia_z_;
    const Precision EIyz = elastic->youngs * profile->product_inertia_yz_;

    // Extension and shear
    Mat3 A = Mat3::Zero();
    A(0, 0) = EA;
    A(1, 1) = GAy;
    A(2, 2) = GAz;

    // Extension/bending coupling by the centroid offset
    Mat3 S = Mat3::Zero();
    S(0, 1) = -profile->offset_z_;
    S(0, 2) =  profile->offset_y_;

    // Torsion and bending about the centroid
    Mat3 D = Mat3::Zero();
    D(0, 0) =  GJ;
    D(1, 1) =  EIy;
    D(2, 2) =  EIz;
    D(1, 2) = -EIyz;
    D(2, 1) = -EIyz;

    Mat6 C;
    C.template block<3, 3>(0, 0) = A;
    C.template block<3, 3>(0, 3) = A * S;
    C.template block<3, 3>(3, 0) = S.transpose() * A;
    C.template block<3, 3>(3, 3) = D + S.transpose() * A * S;
    return C;
}

/**
 * @brief Evaluates the free thermal section strain at one integration point.
 *
 * A temperature that is uniform over the cross-section only stretches the
 * beam axis. With the expansion coefficient alpha and the stress-free
 * reference temperature T0 the free section strain is
 *
 *     epsilon = alpha (sum_a N_a T_a - T0),   gamma_2 = gamma_3 = 0,   K = 0.
 *
 * Without temperature field or thermal expansion the strain is zero.
 *
 * @param point       Integration point.
 * @param temperature Optional nodal temperature field; null means no thermal strain.
 * @return Free thermal section strain in the section frame.
 */
template<Index N>
BeamGeneralizedStrain<> GEBT<N>::thermal_strain(const ReferencePoint& point, const Field* temperature) {
    BeamGeneralizedStrain<> strain;
    if (!temperature) return strain;

    const auto material = this->get_material();
    if (!material->has_thermal_expansion()) return strain;

    // Interpolate the nodal temperatures
    Precision value = Precision(0);
    for (Index node = 0; node < N; ++node) {
        value += point.shape(node) * (*temperature)(this->node_ids[node], 0);
    }

    strain[BeamGeneralizedStrain<>::Component::Epsilon] =
        material->get_thermal_expansion()
        * (value - material->get_thermal_zero_temperature());
    return strain;
}

/**
 * @brief Evaluates the linear elastic section resultants.
 *
 * The resultants act on the mechanical part of the section strain:
 *
 *     [n, m] = C ([Gamma, K]_strain - [Gamma, K]_thermal).
 *
 * @param state       Kinematic state.
 * @param temperature Optional nodal temperature field; null means no thermal strain.
 * @return Resultants at every integration point, moments about the shear point.
 */
template<Index N>
typename GEBT<N>::Resultants GEBT<N>::section_resultants(const Kinematics& state, const Field* temperature) {
    const Mat6    C            = constitutive_matrix();
    const Strains total_strain = strains(state);

    Resultants resultants;
    for (std::size_t ip = 0; ip < state.points.size(); ++ip) {
        const Vec6 mechanical = total_strain[ip].values()
                              - thermal_strain(state.points[ip].reference, temperature).values();
        resultants.emplace_back(Vec6(C * mechanical));
    }
    return resultants;
}

/**
 * @brief Continues section resultants linearly from the base state.
 *
 *     [n, m](q) = [n, m](q0) + C B(q0) (q - q0).
 *
 * @param base_state Kinematic state at q0 with first derivatives.
 * @param resultants Resultants at q0, evaluated at the target temperature.
 * @param delta      Element displacement increment q - q0.
 * @return Continued resultants at every integration point.
 */
template<Index N>
typename GEBT<N>::Resultants GEBT<N>::continue_resultants(
    const Kinematics& base_state,
    const Resultants& resultants,
    const Vec6N&      delta
) {
    const Mat6 C = constitutive_matrix();

    Resultants continued;
    for (std::size_t ip = 0; ip < base_state.points.size(); ++ip) {
        const Vec6 strain_increment = base_state.points[ip].B * delta;
        continued.emplace_back(Vec6(resultants[ip].values() + C * strain_increment));
    }
    return continued;
}

/**
 * @brief Integrates the material part of the tangent, sum_ip w B^T C B.
 *
 * @param state Kinematic state with first derivatives.
 * @return Material tangent.
 */
template<Index N>
typename GEBT<N>::Mat6N GEBT<N>::material_tangent(const Kinematics& state) {
    const Mat6 C = constitutive_matrix();

    Mat6N tangent = Mat6N::Zero();
    for (const PointKinematics& point : state.points) {
        const Mat6x6N CB = C * point.B;
        tangent.noalias() += point.reference.weight * point.B.transpose() * CB;
    }
    return tangent;
}

/**
 * @brief Integrates the exact geometric tangent for given section resultants.
 *
 * The geometric tangent contracts the resultants with the second derivatives
 * of the strain measures. For the scalar
 *
 *     g(z) = n . Exp(phi)^T p + m . J_r(phi) phi',   z = [phi, phi', p],
 *
 * the chain rule separates into
 *
 *     K_geo = sum_ip w ( Z^T g_zz Z + g_z . d2z/dq2 ),   Z = dz/dq.
 *
 * The first part is a 9 x 9 Hessian per integration point. In the second part
 *
 * - phi and phi' depend on q only through the nodal relative rotations, so
 *   their gradients are collected per node over all integration points,
 * - p = D_r^T x' couples the reference node with all nodes, and
 * - x' contains the second derivatives of the rotating nodal offsets.
 *
 * Differentiating d phi = J_r^-1 eta once more gives, with
 * lambda = J_r^-T w,
 *
 *     w . phi_,ij = lambda . ( axial(S_,j^T S_,i + S^T S_,ij) - (J_r,k phi_k,j) phi_,i ).
 *
 * @param state      Kinematic state with first and second frame derivatives.
 * @param resultants Section resultants at every integration point.
 * @return Symmetric geometric tangent.
 */
template<Index N>
typename GEBT<N>::Mat6N GEBT<N>::geometric_tangent(const Kinematics& state, const Resultants& resultants) {
    constexpr Index theta_r = reference_node * dofs_per_node + 3;

    const Frame& frame_r = state.frames[reference_node];
    const Vec3   offset  = shear_point_offset();

    // Gradients with respect to nodal rotation vectors and nodal shear points
    std::array<Vec3, N> rotation_gradient;
    std::array<Vec3, N> position_gradient;
    rotation_gradient.fill(Vec3::Zero());
    position_gradient.fill(Vec3::Zero());

    Mat6N geometric = Mat6N::Zero();

    for (std::size_t ip = 0; ip < state.points.size(); ++ip) {
        const PointKinematics& point = state.points[ip];
        const Vec3             n     = point.reference.weight * resultants[ip].forces();
        const Vec3             m     = point.reference.weight * resultants[ip].moments();

        Mat3                               Y;
        Mat3                               J;
        std::array<Mat3, 3>                dY;
        std::array<Mat3, 3>                dJ;
        std::array<std::array<Mat3, 3>, 3> d2Y;
        std::array<std::array<Mat3, 3>, 3> d2J;
        math::so3::rotation_matrix_second_derivatives(point.rotation, Y, dY, d2Y);
        math::so3::right_jacobian_second_derivatives (point.rotation, J, dJ, d2J);

        // Gradient g_z and Hessian g_zz of the contracted strain measures
        Vec9 gradient = Vec9::Zero();
        Mat9 hessian  = Mat9::Zero();

        for (Index i = 0; i < 3; ++i) {
            gradient(i) = n.dot(dY[i].transpose() * point.tangent_local)
                        + m.dot(dJ[i] * point.rotation_derivative);

            for (Index j = 0; j < 3; ++j) {
                hessian(i, j) = n.dot(d2Y[i][j].transpose() * point.tangent_local)
                              + m.dot(d2J[i][j] * point.rotation_derivative);
            }

            hessian.template block<1, 3>(i, 3) = (dJ[i].transpose() * m).transpose();
            hessian.template block<1, 3>(i, 6) = (dY[i] * n).transpose();
            hessian.template block<3, 1>(3, i) = dJ[i].transpose() * m;
            hessian.template block<3, 1>(6, i) = dY[i] * n;
        }
        gradient.template segment<3>(3) = J.transpose() * m;
        gradient.template segment<3>(6) = Y * n;

        const Mat9x6N hessian_B = hessian * point.local_B;
        geometric.noalias() += point.local_B.transpose() * hessian_B;

        // Second derivatives of p = D_r^T x' without those of x'
        const Vec3 force_local  = gradient.template segment<3>(6);
        const Vec3 force_global = frame_r.value * force_local;

        for (Index i = 0; i < 3; ++i) {
            const Vec6N coupling = point.tangent_B.transpose() * (frame_r.d1[i] * force_local);

            geometric.row(theta_r + i) += coupling.transpose();
            geometric.col(theta_r + i) += coupling;

            for (Index j = 0; j < 3; ++j) {
                geometric(theta_r + i, theta_r + j) += force_local.dot(frame_r.d2[i][j].transpose() * point.tangent);
            }
        }

        // Collect the nodal gradients of phi, phi' and x'
        for (Index node = 0; node < N; ++node) {
            const Precision shape            = point.reference.shape(node);
            const Precision shape_derivative = point.reference.shape_derivative(node);

            rotation_gradient[node] += shape            * gradient.template segment<3>(0)
                                     + shape_derivative * gradient.template segment<3>(3);
            position_gradient[node] += shape_derivative * force_global;
        }
    }

    for (Index node = 0; node < N; ++node) {
        const Frame& frame_a = state.frames[node];
        const Index  theta_a = node * dofs_per_node + 3;

        // Rotating shear-point offset, x_a,ij = D_a,ij o
        for (Index i = 0; i < 3; ++i) {
            for (Index j = 0; j < 3; ++j) {
                geometric(theta_a + i, theta_a + j) += position_gradient[node].dot(frame_a.d2[i][j] * offset);
            }
        }

        if (node == reference_node) continue;

        // Right Jacobian of the relative rotation and lambda = J_r^-T w
        const RelativeRotation& relative = state.relative[node];

        Mat3                J;
        std::array<Mat3, 3> dJ;
        math::so3::right_jacobian_first_derivatives(relative.value, J, dJ);

        const Mat3 S      = frame_r.value.transpose() * frame_a.value;
        const Vec3 lambda = J.inverse().transpose() * rotation_gradient[node];

        // First derivatives S_,i for rotations of the reference node (0-2) and of this node (3-5)
        std::array<Index, 6> dofs;
        std::array<Mat3, 6>  dS;
        for (Index i = 0; i < 3; ++i) {
            dofs[i]     = theta_r + i;
            dofs[i + 3] = theta_a + i;
            dS  [i]     = frame_r.d1[i].transpose() * frame_a.value;
            dS  [i + 3] = frame_r.value.transpose() * frame_a.d1[i];
        }

        for (Index j = 0; j < 6; ++j) {
            // Directional derivative J_r,k phi_k,j
            Mat3 dJ_j = Mat3::Zero();
            for (Index k = 0; k < 3; ++k) {
                dJ_j += relative.B(k, dofs[j]) * dJ[k];
            }

            for (Index i = 0; i < 6; ++i) {
                // Second derivative S_,ij by the nodes that rotate
                Mat3 d2S;
                if      (i < 3 && j < 3) d2S = frame_r.d2[i][j].transpose() * frame_a.value;
                else if (i < 3)          d2S = frame_r.d1[i].transpose()    * frame_a.d1[j - 3];
                else if (j < 3)          d2S = frame_r.d1[j].transpose()    * frame_a.d1[i - 3];
                else                     d2S = frame_r.value.transpose()    * frame_a.d2[i - 3][j - 3];

                const Vec3 increment = math::vee(dS[j].transpose() * dS[i] + S.transpose() * d2S);
                const Vec3 jacobian  = dJ_j * relative.B.col(dofs[i]);

                geometric(dofs[i], dofs[j]) += lambda.dot(increment - jacobian);
            }
        }
    }

    // The exact operator is a Hessian, remove only roundoff asymmetry
    return Precision(0.5) * (geometric + geometric.transpose());
}

/**
 * @brief Evaluates tangent, geometric stiffness and internal force.
 *
 * The complete tangent is evaluated at the base state (u0, T0). Temperature
 * changes enter as finite resultant changes at u0, the displacement dependence
 * is continued linearly:
 *
 *     f(u, T) = f(u0, T) + K(u0, T0) (u - u0).
 *
 * The separate geometric output uses only the resultant increment between the
 * base and the target state.
 *
 * @param tangent_buffer           Optional storage of the complete tangent.
 * @param geometric_tangent_buffer Optional storage of the geometric stiffness increment.
 * @param internal_force_output    Optional ELEMENT_NODAL force accumulator.
 * @param target_displacement      Target displacement u; null selects the base state.
 * @param target_temperature       Target temperature T.
 * @param base_displacement        Base displacement u0; null denotes zero.
 * @param base_temperature         Base temperature T0.
 * @param update_state             Unused, the section law has no history.
 * @return Map onto the first requested matrix, empty for force-only calls.
 */
template<Index N>
MapMatrix GEBT<N>::evaluate(
    Precision*   tangent_buffer,
    Precision*   geometric_tangent_buffer,
    NodeData*    internal_force_output,
    const Field* target_displacement,
    const Field* target_temperature,
    const Field* base_displacement,
    const Field* base_temperature,
    bool         update_state
) {
    (void) update_state;

    const bool with_tangent   = tangent_buffer           != nullptr;
    const bool with_geometric = geometric_tangent_buffer != nullptr;
    const bool with_force     = internal_force_output    != nullptr;

    if (!with_tangent && !with_geometric && !with_force) return MapMatrix(nullptr, 0, 0);

    logging::error(!with_force || target_displacement != nullptr,
        "GEBT: internal force evaluation requires displacement");
    logging::error(!with_force || internal_force_output->components() >= dofs_per_node,
        "GEBT: internal force requires six nodal components");

    // Base state and displacement increment
    const Vec6N q0    = element_displacement(base_displacement);
    const Vec6N q     = target_displacement ? element_displacement(target_displacement) : q0;
    const Vec6N delta = q - q0;

    // A force at the base state itself needs no linear continuation
    const bool affine_force  = with_force   && target_displacement != base_displacement;
    const bool needs_tangent = with_tangent || affine_force;

    const Kinematics state             = kinematics(q0, true, needs_tangent || with_geometric);
    const Resultants base_resultants   = section_resultants(state, base_temperature);
    const Resultants target_resultants = section_resultants(state, target_temperature);

    Mat6N tangent = Mat6N::Zero();
    if (needs_tangent) {
        tangent = material_tangent(state) + geometric_tangent(state, base_resultants);
    }

    // Geometric stiffness of the resultant increment
    if (with_geometric) {
        const Resultants continued = continue_resultants(state, target_resultants, delta);

        Resultants increment;
        for (std::size_t ip = 0; ip < continued.size(); ++ip) {
            increment.emplace_back(Vec6(continued[ip].values() - base_resultants[ip].values()));
        }

        MapMatrix mapped(geometric_tangent_buffer, num_dofs, num_dofs);
        mapped = geometric_tangent(state, increment);
    }

    // Internal force f = sum_ip w B^T [n, m] with linear continuation
    if (with_force) {
        Vec6N force = Vec6N::Zero();
        for (std::size_t ip = 0; ip < state.points.size(); ++ip) {
            const PointKinematics& point = state.points[ip];
            force += point.reference.weight * (point.B.transpose() * target_resultants[ip].values());
        }
        if (affine_force) force += tangent * delta;

        const FieldView nodal_force = internal_force_output->view(this->field_entry);
        for (Index node = 0; node < N; ++node) {
            for (Index dof = 0; dof < dofs_per_node; ++dof) {
                nodal_force(node, dof) += force(node * dofs_per_node + dof);
            }
        }
    }

    if (with_tangent) {
        MapMatrix mapped(tangent_buffer, num_dofs, num_dofs);
        mapped = tangent;
        return mapped;
    }
    if (with_geometric) return MapMatrix(geometric_tangent_buffer, num_dofs, num_dofs);
    return MapMatrix(nullptr, 0, 0);
}

/**
 * @brief Evaluates the elastic stiffness of the reference configuration.
 *
 * @return Material tangent at q = 0.
 */
template<Index N>
typename GEBT<N>::Mat6N GEBT<N>::stiffness_impl() {
    return material_tangent(kinematics(Vec6N::Zero(), true, false));
}

/**
 * @brief Evaluates the geometric stiffness of a perturbation from q = 0.
 *
 * @param target_displacement Target displacement.
 * @param target_temperature  Target temperature.
 * @param base_temperature    Base temperature.
 * @return Geometric stiffness of the resultant increment.
 */
template<Index N>
typename GEBT<N>::Mat6N GEBT<N>::stiffness_geom_impl(
    const Field& target_displacement,
    const Field* target_temperature,
    const Field* base_temperature
) {
    Mat6N geometric;
    evaluate(
        nullptr,
        geometric.data(),
        nullptr,
        &target_displacement,
        target_temperature,
        nullptr,
        base_temperature,
        false
    );
    return geometric;
}

/**
 * @brief Integrates the consistent mass matrix.
 *
 * The section mass about the reference line follows from the centroidal mass
 * by the rigid offset r from the reference line to the centroid,
 *
 *     M_ref = B^T diag(rho A I, rho J) B,   B = [ I  -skew(r) ]
 *                                               [ 0   I       ],
 *
 * and is rotated into global axes. The element mass is
 *
 *     M_ab = sum_ip w N_a N_b M_ref.
 *
 * @return Consistent mass matrix, zero without density.
 */
template<Index N>
typename GEBT<N>::Mat6N GEBT<N>::mass_impl() {
    Mat6N mass = Mat6N::Zero();
    if (!this->get_material()->has_density()) return mass;

    const Profile*  profile = this->get_profile();
    const Precision rho     = this->get_material()->get_density();

    // Rotary inertia of the section about its centroid
    Mat3 inertia = Mat3::Zero();
    inertia(0, 0) =  profile->inertia_y_ + profile->inertia_z_;
    inertia(1, 1) =  profile->inertia_y_;
    inertia(2, 2) =  profile->inertia_z_;
    inertia(1, 2) = -profile->product_inertia_yz_;
    inertia(2, 1) = -profile->product_inertia_yz_;

    Mat6 mass_centroid = Mat6::Zero();
    mass_centroid.template block<3, 3>(0, 0) = rho * profile->area_ * Mat3::Identity();
    mass_centroid.template block<3, 3>(3, 3) = rho * inertia;

    // Rigid offset from the reference line to the centroid
    const Vec3 offset(Precision(0), -profile->reference_y_, -profile->reference_z_);

    Mat6 rigid = Mat6::Identity();
    rigid.template block<3, 3>(0, 3) = -math::skew(offset);

    const Mat6 mass_local = rigid.transpose() * mass_centroid * rigid;

    for (const ReferencePoint& point : reference_points(volume_scheme())) {
        const Mat3 frame = reference_frame(point.r);

        // Rotate the section mass into global axes
        Mat6 rotation = Mat6::Zero();
        rotation.template block<3, 3>(0, 0) = frame.transpose();
        rotation.template block<3, 3>(3, 3) = frame.transpose();

        const Mat6 mass_global = rotation.transpose() * mass_local * rotation;

        for (Index a = 0; a < N; ++a) {
            for (Index b = 0; b < N; ++b) {
                mass.template block<6, 6>(a * dofs_per_node, b * dofs_per_node) +=
                    point.weight * point.shape(a) * point.shape(b) * mass_global;
            }
        }
    }
    return mass;
}

/**
 * @brief Returns the factor between line and volume or mass integrals.
 *
 * @param scale_by_density Whether the material density is included.
 * @return A or rho A.
 */
template<Index N>
Precision GEBT<N>::mass_factor(bool scale_by_density) {
    const Precision area = this->get_profile()->area_;
    if (!scale_by_density) return area;

    const auto material = this->get_material();
    logging::error(material->has_density(),
        "GEBT: material density is required when scale_by_density=true for element ", this->label());
    return area * material->get_density();
}

/**
 * @brief Integrates the reference volume.
 *
 * @return Section area times reference arc length.
 */
template<Index N>
Precision GEBT<N>::volume() {
    Precision length = Precision(0);
    for (const ReferencePoint& point : reference_points(volume_scheme())) length += point.weight;
    return mass_factor(false) * length;
}

/**
 * @brief Integrates a scalar field over the reference volume.
 *
 * @param scale_by_density Whether the integrand is multiplied by the density.
 * @param field            Field in global coordinates.
 * @return Integrated value.
 */
template<Index N>
Precision GEBT<N>::integrate_scalar_field(bool scale_by_density, const ScalarField& field) {
    Precision result = Precision(0);
    for (const ReferencePoint& point : reference_points(volume_scheme())) {
        result += point.weight * field(point.position);
    }
    return mass_factor(scale_by_density) * result;
}

/**
 * @brief Integrates a vector field over the reference volume.
 *
 * @param scale_by_density Whether the integrand is multiplied by the density.
 * @param field            Field in global coordinates.
 * @return Integrated vector.
 */
template<Index N>
Vec3 GEBT<N>::integrate_vector_field(bool scale_by_density, const VecField& field) {
    Vec3 result = Vec3::Zero();
    for (const ReferencePoint& point : reference_points(volume_scheme())) {
        result += point.weight * field(point.position);
    }
    return mass_factor(scale_by_density) * result;
}

/**
 * @brief Integrates a tensor field over the reference volume.
 *
 * @param scale_by_density Whether the integrand is multiplied by the density.
 * @param field            Field in global coordinates.
 * @return Integrated tensor.
 */
template<Index N>
Mat3 GEBT<N>::integrate_tensor_field(bool scale_by_density, const TenField& field) {
    Mat3 result = Mat3::Zero();
    for (const ReferencePoint& point : reference_points(volume_scheme())) {
        result += point.weight * field(point.position);
    }
    return mass_factor(scale_by_density) * result;
}

/**
 * @brief Integrates a vector field into consistent nodal forces.
 *
 * The field is sampled in the reference configuration, so the resulting loads
 * are dead loads: f_a = sum_ip w N_a A rho g(X).
 *
 * @param node_loads       Global nodal load field to increment.
 * @param scale_by_density Whether the integrand is multiplied by the density.
 * @param field            Field in global coordinates.
 */
template<Index N>
void GEBT<N>::integrate_vector_field(
    Field&          node_loads,
    bool            scale_by_density,
    const VecField& field
) {
    const Precision factor = mass_factor(scale_by_density);

    for (const ReferencePoint& point : reference_points(volume_scheme())) {
        const Vec3 force = factor * point.weight * field(point.position);

        // Distribute with the shape functions
        for (Index node = 0; node < N; ++node) {
            for (Index component = 0; component < 3; ++component) {
                node_loads(this->node_ids[node], component) += point.shape(node) * force(component);
            }
        }
    }
}

/**
 * @brief Integrates the shape-function products matching the nodal loads.
 *
 * @param scale_by_density Whether the measure is multiplied by the density.
 * @return M_ab = sum_ip w A rho N_a N_b.
 */
template<Index N>
DynamicMatrix GEBT<N>::integrate_shape_products(bool scale_by_density) {
    const Precision factor = mass_factor(scale_by_density);

    DynamicMatrix products = DynamicMatrix::Zero(N, N);
    for (const ReferencePoint& point : reference_points(volume_scheme())) {
        products += factor * point.weight * (point.shape * point.shape.transpose());
    }
    return products;
}

/**
 * @brief Returns the number of strain integration points.
 *
 * @return N - 1.
 */
template<Index N>
Index GEBT<N>::num_ip() const {
    return strain_scheme().count();
}

/**
 * @brief Returns the natural quadrature weights of the strain points.
 *
 * @return One weight per integration point.
 */
template<Index N>
DynamicVector GEBT<N>::integration_weights() {
    DynamicVector weights(num_ip());
    for (Index ip = 0; ip < num_ip(); ++ip) {
        weights(ip) = strain_scheme().get_point(ip).w;
    }
    return weights;
}

/**
 * @brief Returns the operator from integration points to nodes.
 *
 * The N - 1 points determine a polynomial of degree N - 2, the degree of the
 * strains of a straight element.
 *
 * @return Cached N x (N - 1) matrix.
 */
template<Index N>
const RowMatrix& GEBT<N>::extrapolation_matrix() {
    using math::ExtrapolationBasis;

    if constexpr (N == 2) {
        static const RowMatrix matrix = math::extrapolate(
            stress_strain_ip_rst(), stress_strain_nodal_rst(),
            {ExtrapolationBasis::F1});
        return matrix;
    } else if constexpr (N == 3) {
        static const RowMatrix matrix = math::extrapolate(
            stress_strain_ip_rst(), stress_strain_nodal_rst(),
            {ExtrapolationBasis::F1, ExtrapolationBasis::FR});
        return matrix;
    } else {
        static const RowMatrix matrix = math::extrapolate(
            stress_strain_ip_rst(), stress_strain_nodal_rst(),
            {ExtrapolationBasis::F1, ExtrapolationBasis::FR, ExtrapolationBasis::FRR});
        return matrix;
    }
}

/**
 * @brief Returns the natural coordinates of the nodes.
 *
 * @return One (r, 0, 0) row per node.
 */
template<Index N>
RowMatrix GEBT<N>::stress_strain_nodal_rst() {
    RowMatrix rst = RowMatrix::Zero(N, 3);
    for (Index node = 0; node < N; ++node) rst(node, 0) = node_coordinate(node);
    return rst;
}

/**
 * @brief Returns the natural coordinates of the strain integration points.
 *
 * @return One (r, 0, 0) row per integration point.
 */
template<Index N>
RowMatrix GEBT<N>::stress_strain_ip_rst() {
    RowMatrix rst = RowMatrix::Zero(num_ip(), 3);
    for (Index ip = 0; ip < num_ip(); ++ip) rst(ip, 0) = strain_scheme().get_point(ip).r;
    return rst;
}

/**
 * @brief Recovers generalized strains and section resultants at the IPs.
 *
 * Strains are continued linearly from the base state,
 *
 *     epsilon = epsilon(q0) + B(q0) (q - q0),
 *
 * and the resultants follow the same continuation. Moments refer to the
 * section reference point.
 *
 * @param strain              Optional ELEMENT_IP view of the generalized strains.
 * @param stress              Optional ELEMENT_IP view of the section resultants.
 * @param target_displacement Requested displacement state.
 * @param target_temperature  Requested temperature state.
 * @param zeta                Unused for beams.
 * @param base_displacement   Base displacement state; null denotes zero.
 * @param base_temperature    Unused, the resultants act at the target temperature.
 */
template<Index N>
void GEBT<N>::compute_stress_strain(
    FieldView    strain,
    FieldView    stress,
    const Field& target_displacement,
    const Field* target_temperature,
    Precision    zeta,
    const Field* base_displacement,
    const Field* base_temperature
) {
    (void) zeta;
    (void) base_temperature;
    this->validate_stress_views(strain, stress);

    const Vec6N      q0          = element_displacement(base_displacement);
    const Vec6N      delta       = element_displacement(&target_displacement) - q0;
    const Kinematics state       = kinematics(q0, true, false);
    const Strains    base_strain = strains(state);
    const Resultants resultants  = continue_resultants(state, section_resultants(state, target_temperature), delta);
    const Vec3       lever       = shear_point_offset();

    for (Index ip = 0; ip < num_ip(); ++ip) {
        const Vec6 strain_values = base_strain[ip].values() + state.points[ip].B * delta;
        const Vec6 stress_values = resultants[ip].shifted(lever).values();

        for (Index component = 0; component < num_strains; ++component) {
            if (strain) strain(ip, component) = strain_values(component);
            if (stress) stress(ip, component) = stress_values(component);
        }
    }
}

/**
 * @brief Recovers section forces and moments at the element nodes.
 *
 * The resultants are evaluated at the integration points and extrapolated to
 * the nodes. Forces are written as [N, V2, V3, 0, 0, 0], moments as
 * [T, M2, M3] about the section reference point.
 *
 * @param section_forces      Six-component ELEMENT_NODAL force output.
 * @param section_moments     Three-component ELEMENT_NODAL moment output.
 * @param target_displacement Requested displacement state.
 * @param target_temperature  Requested temperature state.
 * @param base_displacement   Base displacement state; null denotes zero.
 * @param base_temperature    Unused, the resultants act at the target temperature.
 * @return Always true.
 */
template<Index N>
bool GEBT<N>::compute_section_forces(
    Field&       section_forces,
    Field&       section_moments,
    const Field& target_displacement,
    const Field* target_temperature,
    const Field* base_displacement,
    const Field* base_temperature
) {
    (void) base_temperature;

    const Vec6N      q0         = element_displacement(base_displacement);
    const Vec6N      delta      = element_displacement(&target_displacement) - q0;
    const Kinematics state      = kinematics(q0, true, false);
    const Resultants resultants = continue_resultants(state, section_resultants(state, target_temperature), delta);
    const Vec3       lever      = shear_point_offset();

    // Resultants about the reference point, one row per integration point
    RowMatrix ip_values(num_ip(), num_strains);
    for (Index ip = 0; ip < num_ip(); ++ip) {
        ip_values.row(ip) = resultants[ip].shifted(lever).values().transpose();
    }
    const RowMatrix nodal_values = extrapolation_matrix() * ip_values;

    // Split into the force and moment fields
    const FieldView forces  = section_forces .view(this->field_entry);
    const FieldView moments = section_moments.view(this->field_entry);
    for (Index node = 0; node < N; ++node) {
        for (Index component = 0; component < 3; ++component) {
            forces (node, component)     = nodal_values(node, component);
            forces (node, component + 3) = Precision(0);
            moments(node, component)     = nodal_values(node, component + 3);
        }
    }
    return true;
}

// Generate all supported members of the family
template struct GEBT<2>;
template struct GEBT<3>;
template struct GEBT<4>;

} // namespace fem::model
