#pragma once

#include "solve_eigval_common.h"

namespace fem::solver { class ShiftInvertOpGeneral; }

namespace fem::solver::detail {

// Shared limit for both count-based and interval-based full-spectrum solves.
inline constexpr Index max_dense_eigval_size = 2048;

std::vector<EigvalPair>
eigval_simple_cpu(const SparseMatrix& A, Index k, const EigvalOpts& opts);

std::vector<EigvalPair>
eigval_general_cpu(const SparseMatrix& A, const SparseMatrix& B, Index k, const EigvalOpts& opts);

std::vector<EigvalPair>
eigval_general_cpu(const SparseMatrix& A, const SparseMatrix& B, Precision min_val, Precision max_val,
                   const EigvalOpts& opts, bool* interval_unresolved);

std::vector<EigvalPair>
eigval_general_cpu(const SparseMatrix& A, const SparseMatrix& B, const EigvalRange& range,
                   const EigvalOpts& opts, bool* interval_unresolved);

std::vector<EigvalPair>
eigval_simple_dense_cpu(const SparseMatrix& A, const EigvalOpts& opts);

std::vector<EigvalPair>
eigval_general_dense_cpu(const SparseMatrix& A, const SparseMatrix& B, const EigvalOpts& opts);

std::vector<EigvalPair>
eigval_simple_regular_cpu(const SparseMatrix& A, Index k, const EigvalOpts& opts);

std::vector<EigvalPair>
eigval_simple_shiftinvert_cpu(const SparseMatrix& A, Index k, const EigvalOpts& opts);

std::vector<EigvalPair>
eigval_general_shiftinvert_cpu(const SparseMatrix& A, const SparseMatrix& B, Index k, const EigvalOpts& opts);

// Reuse a shifted factorization across repeated range solves.
std::vector<EigvalPair>
eigval_general_shiftinvert_cpu(ShiftInvertOpGeneral& op, const SparseMatrix& B, Index k,
                               const EigvalOpts& opts);

std::vector<EigvalPair>
eigval_general_buckling_cpu(const SparseMatrix& A, const SparseMatrix& B, Index k, const EigvalOpts& opts);

std::vector<EigvalPair>
eigval_general_cayley_cpu(const SparseMatrix& A, const SparseMatrix& B, Index k, const EigvalOpts& opts);

} // namespace fem::solver::detail
