#pragma once
#include <array>
#include <cstddef>

namespace solid_bench_detail {
struct UnifiedSolid {
    UnifiedSolid();
    ~UnifiedSolid();
    UnifiedSolid(const UnifiedSolid&) = delete;
    UnifiedSolid& operator=(const UnifiedSolid&) = delete;

    void run(const std::array<double,24>& X, const std::array<double,24>& u,
             const std::array<double,3>& xi, const std::array<double,6>& S,
             std::array<double,6>& E, std::array<double,144>& B,
             std::array<double,576>& G, double& det);

    static std::size_t graph_nodes();
    static std::size_t storage_bytes();
    static std::size_t dense_storage_bytes();
    static std::size_t numerical_recipes();
    static std::size_t contraction_terms();
private:
    struct Impl;
    Impl* impl;
};
}
