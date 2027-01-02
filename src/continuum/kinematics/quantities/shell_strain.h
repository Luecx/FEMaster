#pragma once

#include "nodal_rotation.h"

namespace fem::kinematics {

// Nodal positions and directors are independent three-coordinate blocks.
// Store rotation derivatives locally and the position derivative implicitly.
// Gram blocks are reused across every strain component and sampling point.
template<int Nodes, int Order = 0>
struct ShellNodalKinematics {
    static constexpr int fields = 2*Nodes;
    static constexpr int dofs = 6*Nodes;
    using Form = StaticMatrix<fields,fields>;
    using Field = StaticMatrix<3,fields>;
    Field y;
    std::array<Quantity<3,3,Order>,Nodes> directors;
    std::conditional_t<(Order >= 2),std::array<std::array<Mat3,fields>,fields>,typename Quantity<3,3,Order>::Empty> gram;

    ShellNodalKinematics(const StaticMatrix<3,Nodes>& positions,
                        const StaticMatrix<3,Nodes>& reference_directors,
                        const std::array<NodalRotation<Order>,Nodes>& rotations) {
        y.template leftCols<Nodes>() = positions;
        for (Index a = 0; a < Nodes; ++a) {
            directors[a] = rotations[a].rotate(reference_directors.col(a));
            y.col(Nodes+a) = directors[a].value;
        }

        if constexpr (Order >= 2) {
            for (Index i = 0; i < fields; ++i)
                for (Index j = i; j < fields; ++j) {
                    if (j < Nodes) gram[i][j].setIdentity();
                    else if (i < Nodes) gram[i][j] = directors[j-Nodes].jacobian;
                    else gram[i][j].noalias() =
                        directors[i-Nodes].jacobian.transpose()*directors[j-Nodes].jacobian;
                }
        }
    }

    static Index offset(Index a) { return 6*(a%Nodes)+(a<Nodes?0:3); }

    // Evaluate 1/2 sum_ij A_ij y_i dot y_j - reference, where A is
    // symmetric and configuration-independent. The full Hessian is filled
    // directly in its 3x3 blocks; there is no intermediate DOF-sized Hessian.
    template<int M>
    void evaluate_component(const Form& A, Precision reference,
                            Quantity<M,dofs,Order>& out, Index k) const {
        const Field grad = y*A;
        out.value(k) = Precision(0.5)*(grad.array()*y.array()).sum()-reference;
        if constexpr (Order >= 2) out.hessian[k].setZero();
        if constexpr (Order >= 1) {
            for (Index i = 0; i < fields; ++i) {
                const Index ii = offset(i);
                if (i < Nodes) out.jacobian.template block<1,3>(k,ii) = grad.col(i).transpose();
                else out.jacobian.template block<1,3>(k,ii).noalias() =
                    grad.col(i).transpose()*directors[i-Nodes].jacobian;
                if constexpr (Order >= 2) {
                    auto& H = out.hessian[k];
                    for (Index j = i; j < fields; ++j) {
                        const Precision weight = A(i,j);
                        if (weight == Precision(0)) continue;
                        const Index jj = offset(j);
                        auto block = H.template block<3,3>(ii,jj);
                        if (j < Nodes) block.diagonal().setConstant(weight);
                        else block.noalias() = weight*gram[i][j];
                        if (i != j) H.template block<3,3>(jj,ii) = block.transpose();
                    }
                    if (i >= Nodes) {
                        auto diagonal = H.template block<3,3>(ii,ii);
                        for (Index v = 0; v < 3; ++v)
                            if (grad(v,i) != Precision(0))
                                diagonal.noalias() += grad(v,i)*directors[i-Nodes].hessian[v];
                    }
                }
            }
        }
    }
};

// Reference coefficients of the quadratic FRT shell strain. Any fixed
// reference-basis or MITC operation can also be applied to these coefficients.
template<int Nodes,int M=8>
struct ShellStrainReference {
    using Form = typename ShellNodalKinematics<Nodes>::Form;
    std::array<Form,M> forms;
    StaticVector<M> reference;

    void set_zero() {
        for (auto& f : forms) f.setZero();
        reference.setZero();
    }

    template<int K, class Derived>
    void add_transformed(const Eigen::MatrixBase<Derived>& A,
                         const ShellStrainReference<Nodes,K>& other) {
        for (Index i = 0; i < M; ++i)
            for (Index j = 0; j < K; ++j)
                if (A(i,j) != Precision(0)) {
                    forms[i].noalias() += A(i,j)*other.forms[j];
                    reference(i) += A(i,j)*other.reference(j);
                }
    }
};

template<int Nodes>
ShellStrainReference<Nodes> compatible_shell_reference(
    const StaticVector<Nodes>& n, const StaticVector<Nodes>& nr,
    const StaticVector<Nodes>& ns, const StaticMatrix<3,Nodes>& X,
    const StaticMatrix<3,Nodes>& D) {
    using Ref = ShellStrainReference<Nodes>;
    using V = StaticVector<2*Nodes>;
    using F = typename Ref::Form;
    V xr=V::Zero(), xs=xr, dr=xr, ds=xr, dv=xr;
    xr.template head<Nodes>()=nr; xs.template head<Nodes>()=ns;
    dr.template tail<Nodes>()=nr; ds.template tail<Nodes>()=ns;
    dv.template tail<Nodes>()=n;
    auto sym=[](const V& a,const V& b)->F {
        return a*b.transpose()+b*a.transpose();
    };
    Ref out;
    out.forms = {xr*xr.transpose(), xs*xs.transpose(), sym(xr,xs),
                 sym(xr,dr),sym(xs,ds),sym(xr,ds)+sym(xs,dr),
                 sym(xr,dv),sym(xs,dv)};
    StaticMatrix<3,2*Nodes> y;
    y.template leftCols<Nodes>()=X;
    y.template rightCols<Nodes>()=D;
    for (Index i = 0; i < 8; ++i)
        out.reference(i)=Precision(0.5)*((y*out.forms[i]).array()*y.array()).sum();
    return out;
}

template<int Nodes,int M=8,int Order=0>
struct ShellStrain : Quantity<M,6*Nodes,Order> {
    ShellStrain(const ShellNodalKinematics<Nodes,Order>& nodes,
                const ShellStrainReference<Nodes,M>& ref, Index active=M) {
        for (Index i=0;i<active;++i)
            nodes.evaluate_component(ref.forms[i],ref.reference(i),*this,i);
        for (Index i=active;i<M;++i) {
            this->value(i)=Precision(0);
            if constexpr (Order >= 1) this->jacobian.row(i).setZero();
            if constexpr (Order >= 2) this->hessian[i].setZero();
        }
    }
};

} // namespace fem::kinematics
