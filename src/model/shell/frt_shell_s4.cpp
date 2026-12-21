/**
 * @file frt_shell_s4.cpp
 * @brief Implements the four-node finite-rotation MITC4 shell element.
 *
 * MITC4 interpolation is performed in natural covariant components before the
 * common shell kernel transforms the final generalized strains into the
 * pointwise orthonormal reference basis. Values and B rows use identical tying
 * coefficients; geometric-resultant weights use the exact transpose.
 *
 * The membrane strains are enhanced by the EAS7 operator. Solving and
 * condensing the enhanced parameters is performed by the common shell kernel.
 *
 * @see FRTShellS4
 *
 * @author Finn Eggers
 * @date 21.07.2026
 */

#include "frt_shell_s4.h"

#include "../../core/logging.h"

namespace fem::model {

/**
 * Constructs the four-node MITC4 finite-rotation shell.
 *
 * @param id Element identifier.
 * @param nodes Four nodal identifiers in positive quadrilateral ordering.
 */
FRTShellS4::FRTShellS4(Index id, const std::array<Index, 4>& nodes)
    : FRTShell<4>       (id, nodes),
      integration_scheme_(math::quadrature::Domain::DOMAIN_ISO_QUAD,
                          math::quadrature::Order::ORDER_CUBIC) {}

/**
 * Returns the public element type identifier.
 *
 * @return String identifier `MITC4FRT`.
 */
std::string FRTShellS4::type_name() const {
    return "MITC4FRT";
}

/**
 * Returns an oriented four-node surface representation.
 *
 * @param surface_id Requested positive or negative shell side.
 * @return Oriented bilinear surface object.
 */
std::shared_ptr<SurfaceInterface> FRTShellS4::surface(Index surface_id) {
    return std::make_shared<Surface4>(
        surface_id == 1
            ? std::array<Index, 4>{
                  this->nodes()[0], this->nodes()[1],
                  this->nodes()[2], this->nodes()[3]
              }
            : std::array<Index, 4>{
                  this->nodes()[3], this->nodes()[2],
                  this->nodes()[1], this->nodes()[0]
              }
    );
}

/**
 * Returns the numerical area quadrature used by the element.
 *
 * @return Cubic quadrilateral quadrature rule.
 */
const math::quadrature::Quadrature& FRTShellS4::integration_scheme() const {
    return integration_scheme_;
}

/**
 * Returns all numerical integration-point coordinates for result storage.
 *
 * @return Matrix of `(r,s,t)` integration-point coordinates.
 */
RowMatrix FRTShellS4::stress_strain_ip_rst() {
    RowMatrix rst(integration_scheme_.count(), 3);
    rst.setZero();

    // Preserve the native quadrature-point ordering used by element assembly
    for (Index ip = 0; ip < integration_scheme_.count(); ++ip) {
        const auto point = integration_scheme_.get_point(ip);
        rst(ip, 0) = point.r;
        rst(ip, 1) = point.s;
    }

    return rst;
}

/**
 * Returns the four natural corner coordinates for nodal result recovery.
 *
 * @return Matrix of `(r,s,t)` nodal coordinates.
 */
RowMatrix FRTShellS4::stress_strain_nodal_rst() {
    RowMatrix rst(4, 3);
    rst << Precision(-1), Precision(-1), Precision(0),
           Precision( 1), Precision(-1), Precision(0),
           Precision( 1), Precision( 1), Precision(0),
           Precision(-1), Precision( 1), Precision(0);
    return rst;
}

/**
 * Evaluates the four bilinear quadrilateral shape functions.
 *
 * @param r First natural coordinate.
 * @param s Second natural coordinate.
 * @return Four bilinear shape-function values.
 */
FRTShellS4::VecN FRTShellS4::shape_function(Precision r, Precision s) const {
    VecN shape;
    shape(0) = Precision(0.25) * (Precision(1) - r) * (Precision(1) - s);
    shape(1) = Precision(0.25) * (Precision(1) + r) * (Precision(1) - s);
    shape(2) = Precision(0.25) * (Precision(1) + r) * (Precision(1) + s);
    shape(3) = Precision(0.25) * (Precision(1) - r) * (Precision(1) + s);
    return shape;
}

/**
 * Evaluates the first natural derivatives of the bilinear shape functions.
 *
 * @param r First natural coordinate.
 * @param s Second natural coordinate.
 * @return Matrix whose rows contain `[dN_i/dr,dN_i/ds]`.
 */
FRTShellS4::MatN2 FRTShellS4::shape_derivative(Precision r, Precision s) const {
    MatN2 derivative;

    derivative(0, 0) = -Precision(0.25) * (Precision(1) - s);
    derivative(0, 1) = -Precision(0.25) * (Precision(1) - r);
    derivative(1, 0) =  Precision(0.25) * (Precision(1) - s);
    derivative(1, 1) = -Precision(0.25) * (Precision(1) + r);
    derivative(2, 0) =  Precision(0.25) * (Precision(1) + s);
    derivative(2, 1) =  Precision(0.25) * (Precision(1) + r);
    derivative(3, 0) = -Precision(0.25) * (Precision(1) + s);
    derivative(3, 1) =  Precision(0.25) * (Precision(1) - r);

    return derivative;
}

/**
 * Returns the natural coordinates of the four quadrilateral corners.
 *
 * @return Matrix containing the node coordinates on `[-1,1]^2`.
 */
FRTShellS4::MatN2 FRTShellS4::node_coords_natural() const {
    MatN2 coordinates;
    coordinates << Precision(-1), Precision(-1),
                   Precision( 1), Precision(-1),
                   Precision( 1), Precision( 1),
                   Precision(-1), Precision( 1);
    return coordinates;
}

/**
 * Returns the four classical MITC4 edge-midpoint tying positions.
 *
 * The ordering is bottom, top, left and right.
 *
 * @return Ordered natural tying-point coordinates.
 */
std::vector<Vec2> FRTShellS4::tying_point_coordinates() const {
    return {
        Vec2(Precision( 0), Precision(-1)),
        Vec2(Precision( 0), Precision( 1)),
        Vec2(Precision(-1), Precision( 0)),
        Vec2(Precision( 1), Precision( 0))
    };
}

/**
 * Applies the classical MITC4 transverse-shear interpolation.
 *
 * `gamma_r3` is interpolated between the bottom and top tying points with `s`.
 * `gamma_s3` is interpolated between the left and right tying points with `r`.
 * The same interpolation is applied to the corresponding B rows.
 *
 * @param data Active tying-point strain and B data.
 * @param point Target natural shell point.
 * @param strain_nat Compatible natural strain vector to modify.
 * @param B_nat Optional compatible natural B matrix to modify.
 */
void FRTShellS4::apply_mitc_natural(
    const EvaluationData& data,
    const ReferencePoint& point,
    Vec8&                 strain_nat,
    Mat8x6N*              B_nat
) const {
    constexpr Index gamma_r3 = 6;
    constexpr Index gamma_s3 = 7;

    const Precision bottom = Precision(0.5) * (Precision(1) - point.s);
    const Precision top    = Precision(0.5) * (Precision(1) + point.s);
    const Precision left   = Precision(0.5) * (Precision(1) - point.r);
    const Precision right  = Precision(0.5) * (Precision(1) + point.r);

    strain_nat(gamma_r3) = bottom * data.tying_strain_nat[0](gamma_r3)
                         + top    * data.tying_strain_nat[1](gamma_r3);
    strain_nat(gamma_s3) = left   * data.tying_strain_nat[2](gamma_s3)
                         + right  * data.tying_strain_nat[3](gamma_s3);

    if (B_nat) {
        // Apply identical edge interpolation to the first strain derivatives
        B_nat->row(gamma_r3) = bottom * data.tying_B_nat[0].row(gamma_r3)
                             + top    * data.tying_B_nat[1].row(gamma_r3);
        B_nat->row(gamma_s3) = left   * data.tying_B_nat[2].row(gamma_s3)
                             + right  * data.tying_B_nat[3].row(gamma_s3);
    }
}

/**
 * Applies the transpose of the classical MITC4 shear interpolation.
 *
 * @param point Integration point defining the four edge coefficients.
 * @param assumed_weights Generalized natural weights after local-basis pull-back.
 * @param compatible_weights Compatible integration-point weights to increment.
 * @param tying_weights Zeroed compatible tying-point weights to increment.
 */
void FRTShellS4::pull_back_mitc_resultants(
    const ReferencePoint& point,
    const Vec8&           assumed_weights,
    Vec8&                 compatible_weights,
    Span<Vec8>            tying_weights
) const {
    constexpr Index gamma_r3 = 6;
    constexpr Index gamma_s3 = 7;

    const Precision bottom = Precision(0.5) * (Precision(1) - point.s);
    const Precision top    = Precision(0.5) * (Precision(1) + point.s);
    const Precision left   = Precision(0.5) * (Precision(1) - point.r);
    const Precision right  = Precision(0.5) * (Precision(1) + point.r);

    // Membrane and curvature components remain compatible at the integration point
    compatible_weights.template segment<6>(0) +=
        assumed_weights.template segment<6>(0);

    // Distribute the two assumed shear weights to their edge tying values
    tying_weights[0](gamma_r3) += bottom * assumed_weights(gamma_r3);
    tying_weights[1](gamma_r3) += top    * assumed_weights(gamma_r3);
    tying_weights[2](gamma_s3) += left   * assumed_weights(gamma_s3);
    tying_weights[3](gamma_s3) += right  * assumed_weights(gamma_s3);
}

/**
 * Returns the number of enhanced membrane parameters.
 *
 * @return Seven EAS7 parameters.
 */
Index FRTShellS4::num_enhanced_modes() const {
    return num_eas_modes;
}

/**
 * Evaluates the EAS7 membrane enhancement operator in the local shell basis.
 *
 * The enhanced natural membrane strains `[eps_rr, eps_ss, gamma_rs]` follow the
 * EAS7 interpolation of Andelfinger and Ramm,
 *
 *     M(r,s) = [ r  0  0  0  rs  0   0  ]
 *              [ 0  s  0  0  0   rs  0  ]
 *              [ 0  0  r  s  0   0   rs ].
 *
 * The natural modes have zero mean. The center Jacobian maps them into an
 * orthonormal tangent frame, and the area ratio det J0 / det J preserves their
 * zero mean in that frame. Transport the center frame to the point normal
 * before expressing the tensor in the pointwise tangent basis. On a planar
 * distorted element this makes the modes orthogonal to constant physical
 * stress even when the pointwise tangent axes rotate. Curvature and
 * transverse-shear rows remain zero.
 *
 * @param point Reference geometry at the target integration or output point.
 * @return Eight-by-seven local enhanced strain operator.
 */
FRTShellS4::Mat8xA FRTShellS4::enhanced_strain_operator(const ReferencePoint& point) const {
    // The constant transformation is taken at the element center
    const ReferencePoint center = make_reference_point(Precision(0), Precision(0), Precision(0));

    const Precision t00 = center.invJ(0, 0);
    const Precision t01 = center.invJ(0, 1);
    const Precision t10 = center.invJ(1, 0);
    const Precision t11 = center.invJ(1, 1);

    // Natural-to-local map of the membrane engineering strains at the center
    StaticMatrix<3, 3> in_plane;
    in_plane << t00 * t00,               t01 * t01,               t00 * t01,
                t10 * t10,               t11 * t11,               t10 * t11,
                Precision(2) * t00 * t10, Precision(2) * t01 * t11, t00 * t11 + t01 * t10;

    // Natural EAS7 interpolation at the target point
    const Precision r    = point.r;
    const Precision s    = point.s;
    const Precision rs   = point.r * point.s;
    const Precision zero = Precision(0);

    StaticMatrix<3, num_eas_modes> modes;
    modes << r   , zero, zero, zero, rs  , zero, zero,
             zero, s   , zero, zero, zero, rs  , zero,
             zero, zero, r   , s   , zero, zero, rs  ;

    // Rotate the center tangent frame onto the point normal along the shortest
    // rotation. The cross-product form of Rodrigues' formula also covers
    // coincident normals, where the rotation is the identity.
    const Vec3 normal_center = center.basis.col(2);
    const Vec3 normal_point  = point.basis.col(2);
    const Vec3 axis          = normal_center.cross(normal_point);
    const Precision denom    = Precision(1) + normal_center.dot(normal_point);

    logging::error(denom > Precision(1e-10),
        "FRTShellS4: cannot transport the enhanced-strain basis between opposite normals in element ", this->label());

    Mat32 transported = center.basis.template leftCols<2>();
    for (Index i = 0; i < 2; ++i) {
        const Vec3 tangent = transported.col(i);
        transported.col(i) = tangent + axis.cross(tangent)
                           + axis.cross(axis.cross(tangent)) / denom;
    }

    // Express the transported engineering strain tensor in the same pointwise
    // basis used by the compatible strains and the section material law.
    const Mat2 basis_map = point.basis.template leftCols<2>().transpose() * transported;
    const Precision a = basis_map(0, 0), b = basis_map(0, 1);
    const Precision c = basis_map(1, 0), d = basis_map(1, 1);

    StaticMatrix<3, 3> strain_map;
    strain_map << a * a,                b * b,                a * b,
                  c * c,                d * d,                c * d,
                  Precision(2) * a * c, Precision(2) * b * d, a * d + b * c;

    Mat8xA G = Mat8xA::Zero(num_strains, num_eas_modes);
    G.template topRows<3>() = (center.detJ / point.detJ) * strain_map * in_plane * modes;

    return G;
}

} // namespace fem::model
