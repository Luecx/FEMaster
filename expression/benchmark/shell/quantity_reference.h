#pragma once

// Included inside the benchmark namespace after Point and Case helpers.
struct QuantityReference {
    using Ref = fem::kinematics::ShellStrainReference<4>;
    std::array<Ref,4> compatible, combined;
    std::array<fem::kinematics::ShellStrainReference<4,1>,4> tying;
    std::array<fem::StaticMatrix<2,4>,4> shear_weights;
};
