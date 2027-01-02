// Adapt FEMaster's production SO(3) derivatives to the legacy reference
// benchmark's row-major layout. Both compared paths use the same primitive.
#include "kernels.h"
#include "../../../src/math/so3.h"

namespace shell_potential {
void rotation(const double* theta,double* R,double* dR,double* d2R) {
    fem::Mat3 value;
    std::array<fem::Mat3,3> d;
    std::array<std::array<fem::Mat3,3>,3> dd;
    fem::math::so3::rotation_matrix_second_derivatives(
        Eigen::Map<const fem::Vec3>(theta),value,d,dd);
    for (int i=0;i<3;++i)
        for (int j=0;j<3;++j) {
            const int k=3*i+j;
            R[k]=value(i,j);
            for (int a=0;a<3;++a) {
                dR[3*k+a]=d[a](i,j);
                for (int b=0;b<3;++b)
                    d2R[9*k+3*a+b]=dd[a][b](i,j);
            }
        }
}
}
