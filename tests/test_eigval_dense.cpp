#include "../src/solve/eigval/solve_eigval.h"

#include <gtest/gtest.h>

#include <cmath>
#include <stdexcept>

using namespace fem;
using namespace fem::solver;

namespace {

constexpr Precision tol = Precision(1e-5);

void expect_pair(const EigvalPair& pair, const SparseMatrix& A,
                 const SparseMatrix& B, const SparseMatrix& metric, Precision value) {
    EXPECT_NEAR(pair.value, value, tol * std::max(Precision(1), std::abs(value)));
    EXPECT_LE((A * pair.vector - pair.value * (B * pair.vector)).norm(),
              tol * std::max(Precision(1), (A * pair.vector).norm()));
    EXPECT_NEAR(pair.vector.dot(metric * pair.vector), Precision(1), tol);
}

} // namespace

TEST(DenseEigval, SimpleFullSpectrumSortingAndModeValidation) {
    SparseMatrix A(3, 3);
    A.insert(0, 0) = -5;
    A.insert(1, 1) = 2;
    A.insert(2, 2) = 1;

    EigvalOpts opts;
    opts.sort = EigvalOpts::Sort::LargestMagn;
    auto pairs = eigvals(CPU, A, 4, opts);
    ASSERT_EQ(pairs.size(), 3u);
    EXPECT_NEAR(pairs[0].value, -5, tol);
    EXPECT_NEAR(pairs[1].value, 2, tol);
    EXPECT_NEAR(pairs[2].value, 1, tol);

    opts.mode = EigvalMode::Buckling;
    EXPECT_THROW(eigvals(CPU, A, 3, opts), std::runtime_error);
}

TEST(DenseEigval, ModalShiftInsideSpectrum) {
    SparseMatrix A(2, 2), B(2, 2);
    A.insert(0, 0) = 1;
    A.insert(1, 1) = 4;
    B.setIdentity();

    EigvalOpts opts;
    opts.mode = EigvalMode::ShiftInvert;
    opts.sigma = 2;
    for (auto mode : {EigvalMode::ShiftInvert, EigvalMode::Cayley}) {
        opts.mode = mode;
        const auto pairs = eigvals(CPU, A, B, 2, opts);
        ASSERT_EQ(pairs.size(), 2u);
        expect_pair(pairs[0], A, B, B, 1);
        expect_pair(pairs[1], A, B, B, 4);
    }
}

TEST(DenseEigval, BucklingWithIndefiniteAndSingularRightMatrix) {
    SparseMatrix A(4, 4), B(4, 4);
    A.setIdentity();
    B.insert(0, 0) = -2;
    B.insert(1, 1) = 4;
    B.insert(2, 2) = Precision(1e-12);

    EigvalOpts opts;
    opts.mode = EigvalMode::Buckling;
    opts.sigma = 1;
    const auto pairs = eigvals(CPU, A, B, 4, opts);
    ASSERT_EQ(pairs.size(), 3u);
    expect_pair(pairs[0], A, B, A, Precision(-0.5));
    expect_pair(pairs[1], A, B, A, Precision(0.25));
    expect_pair(pairs[2], A, B, A, Precision(1e12));
}

TEST(DenseEigval, SingularMassWithRigidBodyMode) {
    SparseMatrix A(3, 3), B(3, 3);
    A.insert(1, 1) = 4;
    A.insert(2, 2) = 1;
    B.insert(0, 0) = 2;
    B.insert(1, 1) = 2;

    EigvalOpts opts;
    opts.mode = EigvalMode::ShiftInvert;
    opts.sigma = -1;
    const auto pairs = eigvals(CPU, A, B, 3, opts);
    ASSERT_EQ(pairs.size(), 2u);
    expect_pair(pairs[0], A, B, B, 0);
    expect_pair(pairs[1], A, B, B, 2);
}

TEST(DenseEigval, RejectsEmptyAndOversizedFullSpectrum) {
    const SparseMatrix empty(0, 0), large(2049, 2049);
    EXPECT_THROW(eigvals(CPU, empty, 1), std::runtime_error);
    EXPECT_THROW(eigvals(CPU, large, 2049), std::runtime_error);
}
