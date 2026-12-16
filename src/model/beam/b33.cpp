/**
 * @file b33.cpp
 * @brief Three-dimensional corotational Euler-Bernoulli beam.
 *
 * The local elastic law is the classical B33 law. The centroid and shear
 * point are transported by the actual nodal rotations, not by linearized
 * offset matrices. The tangent is the Hessian of the local elastic energy
 * in the global total rotation-vector coordinates used by FEMaster.
 */
#include "b33.h"
#include "../../math/so3.h"

#include <algorithm>
#include <array>
#include <cmath>

namespace fem::model {
namespace {

// Small, element-local value/gradient/Hessian helper. All rules are explicit
// chain rules; no expression graph, tape, code generation or finite differences.
// The rotation matrix derivatives themselves come from math::so3.
using V12 = StaticVector<12>;
using M12 = StaticMatrix<12, 12>;

struct Differential {
    Precision v = 0;
    V12 g = V12::Zero();
    M12 h = M12::Zero();

    Differential() = default;
    Differential(Precision value) : v(value) {}

    static Differential variable(Precision value, Index i) {
        Differential a(value);
        a.g(i) = 1;
        return a;
    }
};

Differential operator+(const Differential& a, const Differential& b) {
    Differential c(a.v + b.v);
    c.g = a.g + b.g;
    c.h = a.h + b.h;
    return c;
}
Differential operator-(const Differential& a, const Differential& b) {
    Differential c(a.v - b.v);
    c.g = a.g - b.g;
    c.h = a.h - b.h;
    return c;
}
Differential operator*(const Differential& a, const Differential& b) {
    Differential c(a.v * b.v);
    c.g = a.g * b.v + b.g * a.v;
    c.h = a.h * b.v + b.h * a.v + a.g * b.g.transpose() + b.g * a.g.transpose();
    return c;
}
Differential compose(const Differential& a, Precision value, Precision first, Precision second) {
    Differential c(value);
    c.g = first * a.g;
    c.h = first * a.h + second * (a.g * a.g.transpose());
    return c;
}
Differential reciprocal(const Differential& a) {
    const Precision r = Precision(1) / a.v;
    return compose(a, r, -r*r, Precision(2)*r*r*r);
}
Differential root(const Differential& a) {
    const Precision r = std::sqrt(a.v);
    return compose(a, r, Precision(0.5)/r, -Precision(0.25)/(r*r*r));
}

using DVec = std::array<Differential, 3>;
using DFrame = std::array<DVec, 3>; // columns (spatial directors)

DVec operator+(const DVec& a, const DVec& b) {
    return {a[0]+b[0], a[1]+b[1], a[2]+b[2]};
}
DVec operator-(const DVec& a, const DVec& b) {
    return {a[0]-b[0], a[1]-b[1], a[2]-b[2]};
}
DVec operator*(const DVec& a, const Differential& b) {
    return {a[0]*b, a[1]*b, a[2]*b};
}
Differential dot(const DVec& a, const DVec& b) {
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}
DVec cross(const DVec& a, const DVec& b) {
    return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
}
DVec constant(const Vec3& a) {
    return {Differential(a(0)), Differential(a(1)), Differential(a(2))};
}
DVec unit(const DVec& a) {
    const auto n2 = dot(a,a);
    logging::error(n2.v > Precision(1e-20), "B33: degenerate corotational frame");
    return a * reciprocal(root(n2));
}

DFrame directors(const V12& q, Index node, const Mat3& Q) {
    const Index start = 6*node + 3;
    const Vec3 theta = q.template segment<3>(start);
    Mat3 R;
    std::array<Mat3,3> dR;
    std::array<std::array<Mat3,3>,3> ddR;
    math::so3::rotation_matrix_second_derivatives(theta, R, dR, ddR);
    const Mat3 D = R*Q;
    std::array<Mat3,3> dD;
    std::array<std::array<Mat3,3>,3> ddD;
    for (Index a=0; a<3; ++a) {
        dD[a] = dR[a]*Q;
        for (Index b=0; b<3; ++b) ddD[a][b] = ddR[a][b]*Q;
    }
    DFrame frame;
    for (Index j=0; j<3; ++j) {
        for (Index i=0; i<3; ++i) {
            auto& x = frame[j][i];
            x.v = D(i,j);
            for (Index a=0; a<3; ++a) {
                x.g(start+a) = dD[a](i,j);
                for (Index b=0; b<3; ++b) x.h(start+a,start+b) = ddD[a][b](i,j);
            }
        }
    }
    return frame;
}

// Rotate a rigid cross-section offset expressed in the principal material frame.
DVec offset(const DFrame& D, const Vec3& r) {
    return D[0]*r(0) + D[1]*r(1) + D[2]*r(2);
}

// The transverse director is the symmetric average of the two nodal y/z
// directors, projected onto the chord normal plane. This is equivariant under
// arbitrary superposed rigid rotations and uses both nodes for the frame roll.
DFrame chord_frame(const DVec& chord, const DFrame& D0, const DFrame& D1) {
    const DVec x = unit(chord);
    const DVec candidate = D0[1] + D1[1] + cross(D0[2]+D1[2],x);
    const DVec y = unit(candidate - x*dot(candidate,x));
    return {x,y,cross(x,y)};
}

// log(Q_chord^T D), evaluated on the principal branch. The small-angle
// series avoids differentiating acos at identity. With c=cos(theta),
// f=theta/sin(theta), f'=(c*f-1)/(1-c*c).
DVec relative_angles(const DFrame& frame, const DFrame& D) {
    std::array<std::array<Differential,3>,3> A;
    for (Index i=0; i<3; ++i)
        for (Index j=0; j<3; ++j) A[i][j] = dot(frame[i],D[j]);
    const Differential c = (A[0][0]+A[1][1]+A[2][2]-Precision(1))*Precision(0.5);
    Differential factor;
    if (c.v > Precision(0.99)) {
        const Differential x = Precision(1)-c;
        // Taylor through fourth order in 1-c.
        factor = Precision(1)+x*(Precision(1)/3+x*(Precision(2)/15+
                 x*(Precision(2)/35+x*(Precision(8)/315))));
    } else {
        logging::error(c.v > Precision(-1)+Precision(1e-10),
            "B33: local rotation approaches the principal logarithm singularity; refine the beam mesh");
        const Precision s2 = Precision(1)-c.v*c.v;
        const Precision f = std::acos(c.v)/std::sqrt(s2);
        const Precision fp = (c.v*f-Precision(1))/s2;
        const Precision fpp = (f+Precision(3)*c.v*fp)/s2;
        factor = compose(c,f,fp,fpp);
    }
    const DVec skew{A[2][1]-A[1][2], A[0][2]-A[2][0], A[1][0]-A[0][1]};
    return skew*(factor*Precision(0.5));
}

// Integral of one half of the squared slope of a cubic Hermite displacement
// with zero transverse end translations and local end slopes a,b. This
// captures bowing extension and recovers the classical beam-column initial
// stress matrix for a straight, concentric, axially prestressed beam.
Differential bowing(const Differential& a, const Differential& b, Precision L) {
    return (a*a*Precision(4)-a*b*Precision(2)+b*b*Precision(4))*(L/Precision(60));
}

Vec3 axial_vector(const Mat3& skew) {
    return Vec3(skew(2,1)-skew(1,2), skew(0,2)-skew(2,0), skew(1,0)-skew(0,1))*Precision(0.5);
}

} // namespace

B33::Vec12 B33::element_displacement(const Field* field) const {
    Vec12 q = Vec12::Zero();
    if (field) {
        for (Index node=0; node<2; ++node)
            q.template segment<6>(6*node) = field->row_vec6(node_ids[node]);
    }
    return q;
}

Mat3 B33::reference_section_frame(bool principal) {
    logging::error(this->_model_data && this->_model_data->positions_reference,
        "B33: missing reference coordinates");
    const auto& X = *this->_model_data->positions_reference;
    const Vec3 axis = X.row_vec3(node_ids[1])-X.row_vec3(node_ids[0]);
    logging::error(axis.norm()>Precision(1e-12),"B33: zero reference length");
    const Vec3 x = axis.normalized();
    const Vec3 n = orientation_direction();
    const Vec3 cross_xn = x.cross(n);
    logging::error(cross_xn.norm()>Precision(1e-12),"B33: section direction parallel to beam");
    const Vec3 z = cross_xn.normalized();
    const Vec3 y = z.cross(x);
    const Precision phi = principal ? principal_angle() : Precision(0);
    const Precision c = std::cos(phi), s = std::sin(phi);
    Mat3 Q;
    Q.col(0)=x;
    Q.col(1)=c*y+s*z;
    Q.col(2)=-s*y+c*z;
    return Q;
}

B33::BasicState B33::basic_state(const Vec12& q) {
    const Mat3 Q = reference_section_frame(true);
    const Precision L = length_reference();
    const Profile* p = get_profile();
    Precision cy=-p->reference_y_, cz=-p->reference_z_;
    Precision sy=p->offset_y_-p->reference_y_, sz=p->offset_z_-p->reference_z_;
    rotate_yz_to_principal(principal_angle(),cy,cz);
    rotate_yz_to_principal(principal_angle(),sy,sz);
    const Vec3 rc(0,cy,cz), rs(0,sy,sz);
    const DFrame D0=directors(q,0,Q), D1=directors(q,1,Q);
    DVec chord=constant(Vec3(L*Q.col(0)));
    for (Index i=0; i<3; ++i)
        chord[i]=chord[i]+Differential::variable(q(6+i),6+i)-Differential::variable(q(i),i);

    // Independent reference-to-centroid and reference-to-shear-point maps.
    const DVec cc=chord+offset(D1,rc)-offset(D0,rc);
    const DVec cs=chord+offset(D1,rs)-offset(D0,rs);
    const DFrame Fc=chord_frame(cc,D0,D1);
    const DFrame Fs=chord_frame(cs,D0,D1);
    const DVec ac0=relative_angles(Fc,D0), ac1=relative_angles(Fc,D1);
    const DVec a0=relative_angles(Fs,D0), a1=relative_angles(Fs,D1);

    const Differential extension=root(dot(cc,cc))-L+
        bowing(ac0[1],ac1[1],L)+bowing(ac0[2],ac1[2],L);
    const std::array<Differential,6> basic{
        extension, a1[0]-a0[0], a0[1], a1[1], a0[2], a1[2]
    };
    BasicState result;
    for (Index i=0; i<6; ++i) {
        result.d(i)=basic[i].v;
        result.B.row(i)=basic[i].g.transpose();
        result.H[i]=basic[i].h;
    }
    return result;
}

StaticMatrix<6,6> B33::basic_stiffness() {
    const auto* p=get_profile();
    const auto* e=get_elasticity();
    const Precision L=length_reference(), phi=principal_angle();
    const Precision c=std::cos(phi), s=std::sin(phi);
    const Precision Iy=p->inertia_y_*c*c+p->inertia_z_*s*s-2*p->product_inertia_yz_*s*c;
    const Precision Iz=p->inertia_y_*s*s+p->inertia_z_*c*c+2*p->product_inertia_yz_*s*c;
    StaticMatrix<6,6> K=StaticMatrix<6,6>::Zero();
    K(0,0)=e->youngs*p->area_/L;
    K(1,1)=e->shear*p->torsion_inertia_/L;
    K(2,2)=K(3,3)=4*e->youngs*Iy/L;
    K(2,3)=K(3,2)=2*e->youngs*Iy/L;
    K(4,4)=K(5,5)=4*e->youngs*Iz/L;
    K(4,5)=K(5,4)=2*e->youngs*Iz/L;
    return K;
}

Precision B33::thermal_extension(const Field* temperature) {
    const auto material=get_material();
    if (!temperature || !material->has_thermal_expansion()) return Precision(0);
    const Precision mean=((*temperature)(node_ids[0],0)+(*temperature)(node_ids[1],0))*Precision(0.5);
    return length_reference()*material->get_thermal_expansion()*
        (mean-material->get_thermal_zero_temperature());
}

B33::MechanicalState B33::linearized_state(
    const Vec12& q0, const Vec12& q,
    const Field* base_temperature, const Field* target_temperature,
    bool with_tangent, bool with_force, bool with_geometric
) {
    const BasicState k=basic_state(q0);
    const auto C=basic_stiffness();
    const Vec12 delta=q-q0;
    Vec6 dbase=k.d, dtarget=k.d;
    dbase(0)-=thermal_extension(base_temperature);
    dtarget(0)-=thermal_extension(target_temperature);
    const Vec6 sbase=C*dbase, starget=C*dtarget;
    MechanicalState out;
    // Hessian of 1/2 (d(q)-d_th)^T C (d(q)-d_th).
    if (with_tangent || (with_force && !delta.isZero(Precision(0)))) {
        out.tangent.noalias()=k.B.transpose()*C*k.B;
        for (Index i=0; i<6; ++i) out.tangent+=sbase(i)*k.H[i];
        out.tangent=(out.tangent+out.tangent.transpose()).eval()*Precision(0.5);
    }
    if (with_force) {
        out.force.noalias()=k.B.transpose()*starget;
        out.force.noalias()+=out.tangent*delta;
    }
    if (with_geometric) {
        const Vec6 increment=starget-sbase+C*k.B*delta;
        for (Index i=0; i<6; ++i) out.geometric_increment+=increment(i)*k.H[i];
        out.geometric_increment=(out.geometric_increment+out.geometric_increment.transpose()).eval()*Precision(0.5);
    }
    return out;
}

MapMatrix B33::evaluate(
    Precision* tangent, Precision* geometric_tangent, NodeData* internal_force,
    const Field* target_displacement, const Field* target_temperature,
    const Field* base_displacement, const Field* base_temperature, bool update_state
) {
    (void)update_state; // elastic, history-free
    if (!tangent && !geometric_tangent && !internal_force) return MapMatrix(nullptr,0,0);
    logging::error(!internal_force || target_displacement,
        "B33: internal force requires target displacement");
    const Vec12 q0=element_displacement(base_displacement);
    const Vec12 q=target_displacement ? element_displacement(target_displacement) : q0;
    const auto state=linearized_state(q0,q,base_temperature,target_temperature,
        tangent!=nullptr,internal_force!=nullptr,geometric_tangent!=nullptr);
    if (internal_force) {
        logging::error(internal_force->components>=6,"B33: internal force requires six components");
        for (Index n=0; n<2; ++n)
            for (Index i=0; i<6; ++i)
                (*internal_force)(elem_nodal_offset+n,i)+=state.force(6*n+i);
    }
    if (tangent) {
        MapMatrix mapped(tangent,12,12);
        mapped=state.tangent;
    }
    if (geometric_tangent) {
        MapMatrix mapped(geometric_tangent,12,12);
        mapped=state.geometric_increment;
    }
    if (tangent) return MapMatrix(tangent,12,12);
    if (geometric_tangent) return MapMatrix(geometric_tangent,12,12);
    return MapMatrix(nullptr,0,0);
}

B33::Mat12 B33::stiffness_geom_impl(
    const Field& target_displacement, const Field* target_temperature,
    const Field* base_temperature
) {
    return linearized_state(Vec12::Zero(),element_displacement(&target_displacement),
        base_temperature,target_temperature,false,false,true).geometric_increment;
}

void B33::compute_stress_strain(
    FieldView strain, FieldView stress, const Field& target_displacement,
    const Field* target_temperature, Precision zeta,
    const Field* base_displacement, const Field* base_temperature
) {
    (void)zeta;
    (void)base_temperature;
    this->validate_stress_views(strain,stress);
    const Vec12 q0=element_displacement(base_displacement);
    const Vec12 q=element_displacement(&target_displacement);
    const BasicState k=basic_state(q0);
    const Precision extension=k.d(0)+(k.B*(q-q0))(0);
    const Precision epsilon=extension/length_reference();
    const Precision axial=basic_stiffness()(0,0)*(extension-thermal_extension(target_temperature));
    // Preserve the B33 axial-only IP stress/strain contract. Full end forces
    // and moments are available through compute_section_forces.
    for (Index ip=0; ip<num_ip(); ++ip) {
        if (strain) for (Index i=0; i<strain.components; ++i) strain(ip,i)=i==0?epsilon:Precision(0);
        if (stress) for (Index i=0; i<stress.components; ++i) stress(ip,i)=i==0?axial:Precision(0);
    }
}

bool B33::compute_section_forces(
    Field& section_forces, Field& section_moments,
    const Field& target_displacement, const Field* target_temperature,
    const Field* base_displacement, const Field* base_temperature
) {
    const Vec12 q0=element_displacement(base_displacement);
    const Vec12 q=element_displacement(&target_displacement);
    const auto state=linearized_state(q0,q,base_temperature,target_temperature,false,true,false);
    const Mat3 Q=reference_section_frame(false);
    for (Index n=0; n<2; ++n) {
        // Generalized rotation-vector forces are not spatial moments.
        // Recover the latter by virtual work: f_theta = J^T m_spatial.
        const Vec3 theta=q0.template segment<3>(6*n+3);
        Mat3 R,J;
        std::array<Mat3,3> dR;
        math::so3::rotation_matrix_first_derivatives(theta,R,dR);
        for (Index j=0; j<3; ++j) J.col(j)=axial_vector(Mat3(dR[j]*R.transpose()));
        logging::error(std::abs(J.determinant())>Precision(1e-10),
            "B33: singular total rotation-vector chart in section force recovery");
        const Mat3 D=R*Q;
        const Precision sign=n==0?Precision(-1):Precision(1);
        const Vec3 f=sign*D.transpose()*state.force.template segment<3>(6*n);
        const Vec3 m=sign*D.transpose()*J.transpose().inverse()*state.force.template segment<3>(6*n+3);
        const Index row=elem_nodal_offset+n;
        for (Index i=0; i<3; ++i) {
            section_forces(row,i)=f(i);
            section_forces(row,i+3)=Precision(0);
            section_moments(row,i)=m(i);
        }
    }
    return true;
}

} // namespace fem::model
