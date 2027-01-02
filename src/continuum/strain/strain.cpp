#include "strain.h"

namespace fem::detail {

Mat6 strain_transformation_matrix(const cos::Basis& from_basis,
                                       const cos::Basis& to_basis) {
    // Direction cosines R_ij = e_i^to . e_j^from
    const Mat3 R = to_basis.transpose() * from_basis;

    const Precision R11 = R(0, 0);
    const Precision R12 = R(0, 1);
    const Precision R13 = R(0, 2);
    const Precision R21 = R(1, 0);
    const Precision R22 = R(1, 1);
    const Precision R23 = R(1, 2);
    const Precision R31 = R(2, 0);
    const Precision R32 = R(2, 1);
    const Precision R33 = R(2, 2);

    // Rows 0-2: normal components E'_ii = R_ik R_il E_kl. Each off-diagonal pair
    // E_kl + E_lk contributes R_ik R_il once per engineering shear gamma_kl.
    //
    // Rows 3-5: engineering shears gamma'_ij = 2 E'_ij = 2 R_ik R_jl E_kl. The
    // normal columns carry the factor 2 explicitly, the shear columns combine
    // the two symmetric contributions R_ik R_jl + R_il R_jk.
    Mat6 transformation;
    transformation <<
        R11 * R11, R12 * R12, R13 * R13, R12 * R13, R11 * R13, R11 * R12,
        R21 * R21, R22 * R22, R23 * R23, R22 * R23, R21 * R23, R21 * R22,
        R31 * R31, R32 * R32, R33 * R33, R32 * R33, R31 * R33, R31 * R32,
        Precision(2) * R21 * R31, Precision(2) * R22 * R32, Precision(2) * R23 * R33, R22 * R33 + R23 * R32, R21 * R33 + R23 * R31, R21 * R32 + R22 * R31,
        Precision(2) * R11 * R31, Precision(2) * R12 * R32, Precision(2) * R13 * R33, R12 * R33 + R13 * R32, R11 * R33 + R13 * R31, R11 * R32 + R12 * R31,
        Precision(2) * R11 * R21, Precision(2) * R12 * R22, Precision(2) * R13 * R23, R12 * R23 + R13 * R22, R11 * R23 + R13 * R21, R11 * R22 + R12 * R21;
    return transformation;
}

} // namespace fem::detail
