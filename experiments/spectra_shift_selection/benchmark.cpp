#include <Eigen/Core>
#include <Eigen/SparseCore>
#include <Eigen/SparseCholesky>
#include <Eigen/SparseLU>
#include <Spectra/MatOp/SparseSymMatProd.h>
#include <Spectra/SymGEigsShiftSolver.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <vector>

using Matrix = Eigen::SparseMatrix<double>;
using Vector = Eigen::VectorXd;
using Rule = Spectra::SortRule;
using Clock = std::chrono::steady_clock;

struct Problem {
    Matrix A, B;
    std::vector<double> spectrum;
};

// Anisotropic five-point Laplacian: a sparse coupled model with an
// analytically known spectrum and no need for a dense reference solve.
Problem make_problem(int side) {
    constexpr double a = 1.137;
    const int n = side * side;
    std::vector<Eigen::Triplet<double>> entries;
    entries.reserve(5 * n);
    for (int i = 0; i < side; ++i) {
        for (int j = 0; j < side; ++j) {
            const int p = i * side + j;
            entries.emplace_back(p, p, 2 * (1 + a));
            if (i > 0) entries.emplace_back(p, p - side, -a);
            if (i + 1 < side) entries.emplace_back(p, p + side, -a);
            if (j > 0) entries.emplace_back(p, p - 1, -1);
            if (j + 1 < side) entries.emplace_back(p, p + 1, -1);
        }
    }
    Problem p{Matrix(n, n), Matrix(n, n), {}};
    p.A.setFromTriplets(entries.begin(), entries.end());
    p.A.makeCompressed();
    p.B.setIdentity();
    p.B.makeCompressed();
    p.spectrum.reserve(n);
    for (int i = 1; i <= side; ++i) {
        for (int j = 1; j <= side; ++j) {
            const double x = std::sin(i * std::numbers::pi / (2 * (side + 1)));
            const double y = std::sin(j * std::numbers::pi / (2 * (side + 1)));
            p.spectrum.push_back(4 * (x * x + a * y * y));
        }
    }
    std::sort(p.spectrum.begin(), p.spectrum.end());
    return p;
}

template<class Factor>
class CachedShift {
public:
    using Scalar = double;
    CachedShift(const Matrix& A, const Matrix& B, double sigma)
        : n_(A.rows()), sigma_(sigma) {
        Matrix S = A - sigma * B;
        S.makeCompressed();
        factor_.compute(S);
        if (factor_.info() != Eigen::Success)
            throw std::runtime_error("Shifted factorization failed");
    }
    Eigen::Index rows() const { return n_; }
    Eigen::Index cols() const { return n_; }
    void set_shift(const double& sigma) {
        if (sigma != sigma_) throw std::runtime_error("Unexpected shift change");
    }
    void perform_op(const double* x, double* y) const {
        Eigen::Map<Vector> out(y, n_);
        out = factor_.solve(Eigen::Map<const Vector>(x, n_));
        ++operations;
    }
    mutable long long operations = 0;
private:
    Eigen::Index n_;
    double sigma_;
    Factor factor_;
};

template<class Op>
bool benchmark(const Problem& p, Op& op, int rank, double sigma, int k, Rule rule) {
    using BOp = Spectra::SparseSymMatProd<double>;
    BOp bop(p.B);
    const int n = static_cast<int>(p.A.rows());
    int requested = std::min(n - 1, rule == Rule::LargestMagn ? 2 * k : k);
    int calls = 0, iterations = 0;
    std::vector<double> valid;
    double max_residual = 0;
    bool ok = false;
    op.operations = 0;
    const auto start = Clock::now();
    for (;;) {
        ++calls;
        const int ncv = std::min(n, 2 * requested + 20);
        Spectra::SymGEigsShiftSolver<Op, BOp, Spectra::GEigsMode::ShiftInvert>
            eig(op, bop, requested, ncv, sigma);
        eig.init();
        const auto converged = eig.compute(rule, 3000, 1e-8, Rule::SmallestAlge);
        iterations += eig.num_iterations();
        if (eig.info() != Spectra::CompInfo::Successful || converged != requested)
            break;

        const Vector values = eig.eigenvalues();
        const Eigen::MatrixXd vectors = eig.eigenvectors();
        valid.clear();
        max_residual = 0;
        for (Eigen::Index i = 0; i < values.size(); ++i) {
            if (values(i) <= sigma) continue;
            if (static_cast<int>(valid.size()) >= k) break;
            const Vector x = vectors.col(i);
            const Vector ax = p.A * x;
            const Vector bx = p.B * x;
            const double residual = (ax - values(i) * bx).norm()
                                  / (ax.norm() + std::abs(values(i)) * bx.norm());
            max_residual = std::max(max_residual, residual);
            valid.push_back(values(i));
        }

        if (static_cast<int>(valid.size()) >= k) {
            ok = max_residual < 1e-6;
            for (int i = 0; i < k; ++i)
                ok = ok && std::abs(valid[i] - p.spectrum[rank + i]) < 1e-8;
            break;
        }
        if (rule != Rule::LargestMagn || requested == n - 1) break;
        requested = std::min(n - 1, 2 * requested);
    }
    const double seconds = std::chrono::duration<double>(Clock::now() - start).count();
    std::cout << (rule == Rule::LargestAlge ? "LargestAlge(k)" : "LargestMagn(2k, adaptive)")
              << " k=" << k << " rank=" << rank
              << " requested=" << requested << " calls=" << calls
              << " solves=" << op.operations << " iterations=" << iterations
              << " seconds=" << seconds << " residual=" << max_residual
              << " " << (ok ? "PASS" : "FAIL") << std::endl;
    return ok;
}

template<class Factor>
bool run_backend(const Problem& p, const char* name, int rank, int k) {
    const double sigma = rank == 0 ? 0.0
        : (p.spectrum[rank - 1] + p.spectrum[rank]) / 2;
    const auto start = Clock::now();
    CachedShift<Factor> op(p.A, p.B, sigma);
    const double factor_time = std::chrono::duration<double>(Clock::now() - start).count();
    std::cout << name << " N=" << p.A.rows() << " sigma=" << sigma
              << " factor_seconds=" << factor_time << std::endl;
    const bool a = benchmark(p, op, rank, sigma, k, Rule::LargestAlge);
    const bool m = benchmark(p, op, rank, sigma, k, Rule::LargestMagn);
    return a && m;
}

int main() {
    Eigen::setNbThreads(1);
    std::cout << std::setprecision(10);
    bool ok = true;
    for (int side : {100, 200}) {
        const Problem p = make_problem(side);
        for (const auto& [rank, k] : std::vector<std::pair<int, int>>{
                {0, 10}, {100, 10}, {300, 30}, {1000, 30}, {5000, 10}}) {
            try {
                ok = run_backend<Eigen::SparseLU<Matrix>>(p, "SparseLU", rank, k) && ok;
                ok = run_backend<Eigen::SimplicialLDLT<Matrix>>(p, "SimplicialLDLT", rank, k) && ok;
            } catch (const std::exception& e) {
                std::cout << "FAIL: " << e.what() << std::endl;
                ok = false;
            }
        }
    }
    return ok ? 0 : 1;
}
