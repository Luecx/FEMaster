#pragma once
#include <array>

namespace solid_compare {

inline constexpr int signs[8][3] = {
    {-1,-1,-1},{1,-1,-1},{1,1,-1},{-1,1,-1},
    {-1,-1,1},{1,-1,1},{1,1,1},{-1,1,1}
};

struct Case {
    std::array<double,24> X, u;
    std::array<double,3> xi;
    std::array<double,6> S;
};

struct Result {
    std::array<double,6> E;
    std::array<double,144> B;
    std::array<double,576> G;
    double det;
};

void legacy(const Case&, Result&);

} // namespace solid_compare
