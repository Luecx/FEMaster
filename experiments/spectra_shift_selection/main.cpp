#include <Eigen/Core>
#include <Eigen/Eigenvalues>
#include <Eigen/SparseCore>
#include <Eigen/SparseCholesky>
#include <Spectra/MatOp/SparseSymMatProd.h>
#include <Spectra/MatOp/SymShiftInvert.h>
#include <Spectra/SymGEigsShiftSolver.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

using Matrix = Eigen::SparseMatrix<double>;
using Vector = Eigen::VectorXd;
using Rule = Spectra::SortRule;

// Independent copy of the essential non-MKL shifted solve used by FEMaster.
class LDLTShift {
public:
    using Scalar = double;
    LDLTShift(const Matrix& A, const Matrix& B) : A_(A), B_(B) {}
    Eigen::Index rows() const { return A_.rows(); }
    Eigen::Index cols() const { return A_.cols(); }
    void set_shift(const double& sigma) {
        Matrix S = A_ - sigma * B_;
        S.makeCompressed();
        solver_.compute(S);
        if (solver_.info() != Eigen::Success)
            throw std::runtime_error("SimplicialLDLT factorization failed");
    }
    void perform_op(const double* x, double* y) const {
        Eigen::Map<Vector> result(y, rows());
        result = solver_.solve(Eigen::Map<const Vector>(x, rows()));
    }

private:
    const Matrix& A_;
    const Matrix& B_;
    Eigen::SimplicialLDLT<Matrix> solver_;
};

struct Problem {
    Matrix A, B;
    Vector reference;
};

// B = D^2, A = D Q diag(1,...,n) Q^T D.
// Q is either identity or a sequence of orthogonal plane rotations.
// Both examples have exactly the same known generalized spectrum.
Problem make_problem(int n, bool coupled) {
    Vector lambda = Vector::LinSpaced(n, 1.0, double(n));
    Vector d = Vector::LinSpaced(n, 1.0, 2.0);
    Eigen::MatrixXd Q = Eigen::MatrixXd::Identity(n, n);
    if (coupled) {
        for (int i = 0; i + 1 < n; ++i) {
            const Eigen::VectorXd u = Q.col(i);
            const Eigen::VectorXd v = Q.col(i + 1);
            Q.col(i)     = 0.8 * u + 0.6 * v;
            Q.col(i + 1) = -0.6 * u + 0.8 * v;
        }
    }
    Eigen::MatrixXd A = d.asDiagonal() * Q * lambda.asDiagonal()
                      * Q.transpose() * d.asDiagonal();
    Matrix B(n, n);
    for (int i = 0; i < n; ++i)
        B.insert(i, i) = d(i) * d(i);
    B.makeCompressed();
    Matrix As = A.sparseView();
    As.makeCompressed();
    // Independently verify the manufactured spectrum with a dense solver.
    Eigen::GeneralizedSelfAdjointEigenSolver<Eigen::MatrixXd> dense{
        Eigen::MatrixXd(As), Eigen::MatrixXd(B)};
    if (dense.info() != Eigen::Success ||
        (dense.eigenvalues() - lambda).cwiseAbs().maxCoeff() > 1e-10)
        throw std::runtime_error("Reference eigensolve failed");
    return {As, B, dense.eigenvalues()};
}

const char* rule_name(Rule rule) {
    switch (rule) {
        case Rule::LargestMagn: return "LargestMagn";
        case Rule::LargestAlge: return "LargestAlge";
        case Rule::SmallestAlge: return "SmallestAlge";
        default: throw std::runtime_error("Unexpected selection rule");
    }
}

std::vector<double> expected(const Vector& lambda, double sigma, int k, Rule rule) {
    std::vector<double> values(lambda.data(), lambda.data() + lambda.size());
    std::sort(values.begin(), values.end(), [=](double a, double b) {
        const double x = 1.0 / (a - sigma);
        const double y = 1.0 / (b - sigma);
        switch (rule) {
            case Rule::LargestMagn: return std::abs(x) > std::abs(y);
            case Rule::LargestAlge: return x > y;
            case Rule::SmallestAlge: return x < y;
            default: return false;
        }
    });
    values.resize(k);
    std::sort(values.begin(), values.end());
    return values;
}

void print_values(const std::vector<double>& values) {
    for (double v : values)
        std::cout << ' ' << v;
    std::cout << '\n';
}

template<class Op>
bool run_case(Op& op, const Problem& p, double sigma, int k, int ncv, Rule rule) {
    using BOp = Spectra::SparseSymMatProd<double>;
    BOp bop(p.B);
    Spectra::SymGEigsShiftSolver<Op, BOp, Spectra::GEigsMode::ShiftInvert>
        eig(op, bop, k, ncv, sigma);
    eig.init();

    // Selection acts on the transformed spectrum. The fourth argument
    // controls only the final ordering of the physical eigenvalues.
    const auto nconv = eig.compute(rule, 3000, 1e-10, Rule::SmallestAlge);
    const Vector values = eig.eigenvalues();
    const Eigen::MatrixXd vectors = eig.eigenvectors();
    const auto want = expected(p.reference, sigma, k, rule);
    std::vector<double> got;
    for (Eigen::Index i = 0; i < values.size(); ++i) got.push_back(values(i));

    double max_residual = 0.0;
    for (Eigen::Index i = 0; i < values.size(); ++i) {
        const Vector x = vectors.col(i);
        const Vector ax = p.A * x;
        const Vector bx = p.B * x;
        const double residual = (ax - values(i) * bx).norm()
                              / (ax.norm() + std::abs(values(i)) * bx.norm());
        if (!std::isfinite(residual)) {
            max_residual = 1.0;
            break;
        }
        max_residual = std::max(max_residual, residual);
    }

    bool ok = eig.info() == Spectra::CompInfo::Successful
           && nconv == k && got.size() == want.size();
    if (ok) {
        for (int i = 0; i < k; ++i)
            ok = ok && std::abs(got[i] - want[i]) < 1e-7;
    }
    ok = ok && max_residual < 1e-8;

    const auto above = std::count_if(got.begin(), got.end(),
                                     [=](double x) { return x > sigma; });
    std::cout << "  " << rule_name(rule) << " | sigma=" << sigma
              << " k=" << k << " ncv=" << ncv
              << " | converged=" << nconv
              << " | above=" << above
              << " | iterations=" << eig.num_iterations()
              << " | max residual=" << max_residual
              << " | " << (ok ? "PASS" : "FAIL") << '\n';
    std::cout << "    expected:"; print_values(want);
    std::cout << "    actual:  "; print_values(got);
    return ok;
}

int main() {
    constexpr int n = 60;
    constexpr int k = 5;
    int passed = 0, failed = 0;
    std::cout << std::setprecision(10);

    for (bool coupled : {false, true}) {
        const Problem p = make_problem(n, coupled);
        std::cout << "\nMatrix: " << (coupled ? "coupled" : "diagonal")
                  << " | generalized eigenvalues: 1,...," << n << '\n';
        // Below the spectrum, inside it, only one above, none above.
        for (double sigma : {0.5, 30.25, 30.999, 59.25, 61.0}) {
            for (int ncv : {2 * k + 2, n}) {
                for (Rule rule : {Rule::LargestMagn, Rule::LargestAlge, Rule::SmallestAlge}) {
                    for (bool ldlt : {false, true}) {
                        std::cout << (ldlt ? "Eigen SimplicialLDLT" : "Spectra built-in sparse LU") << '\n';
                        bool ok = false;
                        try {
                            if (ldlt) {
                                LDLTShift op(p.A, p.B);
                                ok = run_case(op, p, sigma, k, ncv, rule);
                            } else {
                                Spectra::SymShiftInvert<double, Eigen::Sparse, Eigen::Sparse>
                                    op(p.A, p.B);
                                ok = run_case(op, p, sigma, k, ncv, rule);
                            }
                        } catch (const std::exception& e) {
                            std::cout << "  FAIL: " << e.what() << '\n';
                        }
                        if (ok) ++passed;
                        else ++failed;
                    }
                }
            }
        }
    }

    std::cout << "\nSummary: " << passed << " passed, " << failed << " failed\n";
    return failed == 0 ? 0 : 1;
}
