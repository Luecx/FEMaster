#pragma once
#include <array>
#include <cstddef>

namespace solid_full {
using Coordinates = std::array<double,24>; // node-major XYZ
using Material = std::array<double,36>;    // row-major, all entries independent
using Stiffness = std::array<double,576>;  // column-major, like FEMaster

struct Case {
    Coordinates X, u;
    Material C;
};

inline constexpr int signs[8][3] = {
    {-1,-1,-1},{1,-1,-1},{1,1,-1},{-1,1,-1},
    {-1,-1,1},{1,-1,1},{1,1,1},{-1,1,1}
};
inline constexpr double gauss = 0.5773502691896257645;
inline constexpr auto points = [] {
    std::array<std::array<double,3>,8> result{};
    for (std::size_t i=0;i<8;++i)
        for (std::size_t j=0;j<3;++j) result[i][j]=((i>>(2-j))&1) ? -gauss : gauss;
    return result;
}();

void unified(const Case&,Stiffness&);
void unified_ip(const Case&,const std::array<double,3>&,Stiffness&);
// Experimental source-generated backend, only linked by the SSA target.
void ssa(const Case&,Stiffness&);
void ssa_ip(const Case&,const std::array<double,3>&,Stiffness&);
std::size_t ssa_nodes();
std::size_t ssa_arithmetic();
std::size_t ssa_stores();
void ssa_scheduled(const Case&,Stiffness&);
void ssa_scheduled_ip(const Case&,const std::array<double,3>&,Stiffness&);
std::size_t ssa_schedule_groups();
void ssa_hybrid(const Case&,Stiffness&);
void ssa_hybrid_ip(const Case&,const std::array<double,3>&,Stiffness&);
std::size_t hybrid_products();
std::size_t hybrid_scalar_arithmetic();
std::size_t hybrid_matrix_arithmetic();
void ssa_hybrid_fused(const Case&,Stiffness&);
void ssa_hybrid_fused_ip(const Case&,const std::array<double,3>&,Stiffness&);
std::size_t fused_epilogues();
std::size_t fused_scalar_arithmetic();
std::size_t fused_epilogue_arithmetic();

std::size_t graph_nodes();
std::size_t storage_bytes();
std::size_t numerical_recipes();
std::size_t contraction_terms();

} // namespace solid_full
