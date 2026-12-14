#include "../src/solve/eigval/solve_eigval.h"

#include <gtest/gtest.h>
#include <cmath>

using namespace fem;
using namespace fem::solver;

namespace {

struct Spectrum {
    SparseMatrix A, B;
    explicit Spectrum(Index n) : A(n, n), B(n, n) {
        for (Index i = 0; i < n; ++i) {
            B.insert(i, i) = Precision(2);
            A.insert(i, i) = Precision(2 * i);
        }
        A.makeCompressed();
        B.makeCompressed();
    }
};

EigvalOpts modal_opts() {
    EigvalOpts opts;
    opts.mode = EigvalMode::ShiftInvert;
    opts.sigma = -0.01;
    opts.sort = EigvalOpts::Sort::LargestMagn;
    return opts;
}

void expect_modes(const std::vector<EigvalPair>& pairs, std::initializer_list<Precision> expected,
                  const Spectrum& s) {
    ASSERT_EQ(pairs.size(), expected.size());
    Index i = 0;
    for (Precision value : expected) {
        const auto& p = pairs[i++];
        EXPECT_NEAR(p.value, value, Precision(2e-4));
        EXPECT_NEAR(p.vector.dot(s.B * p.vector), Precision(1), Precision(1e-4));
        EXPECT_LT((s.A * p.vector - p.value * (s.B * p.vector)).norm(), Precision(1e-3));
    }
}

} // namespace

TEST(EigvalRange, CountOnlyAndLowerOnly) {
    Spectrum s(60);
    expect_modes(eigvals(CPU, s.A, s.B, EigvalRange{std::nullopt, std::nullopt, 3, true}, modal_opts()),
                 {0, 1, 2}, s);
    expect_modes(eigvals(CPU, s.A, s.B, EigvalRange{10, std::nullopt, 3, true}, modal_opts()),
                 {10, 11, 12}, s);
}

TEST(EigvalRange, CountLimitedClosedInterval) {
    Spectrum s(60);
    expect_modes(eigvals(CPU, s.A, s.B, EigvalRange{10, 20, 3, true}, modal_opts()),
                 {10, 11, 12}, s);
    expect_modes(eigvals(CPU, s.A, s.B, EigvalRange{10, 11, 5, true}, modal_opts()),
                 {10, 11}, s);
    expect_modes(eigvals(CPU, s.A, s.B, EigvalRange{10.2, 10.8, 5, true}, modal_opts()), {}, s);
}

TEST(EigvalRange, CompleteOpenAndClosedIntervals) {
    Spectrum s(60);
    expect_modes(eigvals(CPU, s.A, s.B, Precision(10), Precision(14), modal_opts()),
                 {11, 12, 13}, s);
    expect_modes(eigvals(CPU, s.A, s.B, EigvalRange{10, 14, 0, true}, modal_opts()),
                 {10, 11, 12, 13, 14}, s);
    expect_modes(eigvals(CPU, s.A, s.B, EigvalRange{std::nullopt, 2, 0, true}, modal_opts()),
                 {0, 1, 2}, s);
}

TEST(EigvalRange, FewerModesAboveShiftAndSmallFullSpectrum) {
    Spectrum s(6);
    expect_modes(eigvals(CPU, s.A, s.B, EigvalRange{4, std::nullopt, 4, true}, modal_opts()),
                 {4, 5}, s);
    expect_modes(eigvals(CPU, s.A, s.B, EigvalRange{7, std::nullopt, 3, true}, modal_opts()), {}, s);
    expect_modes(eigvals(CPU, s.A, s.B, EigvalRange{0, 5, 0, true}, modal_opts()),
                 {0, 1, 2, 3, 4, 5}, s);
    Spectrum one(1);
    expect_modes(eigvals(CPU, one.A, one.B, EigvalRange{std::nullopt, 1, 0, true}, modal_opts()), {0}, one);
}
