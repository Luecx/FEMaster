/**
 * @file solve_eigval_cpu.cpp
 * @brief Dispatches CPU eigenvalue solves and extracts generalized modal intervals.
 *
 * Count-based solves are forwarded to the regular, shift-invert, buckling or
 * Cayley implementation. Interval extraction uses generalized shift-invert and
 * supports optional bounds and a maximum mode count. With MKL, inertia at
 * the shifted bounds limits the requested number of modes. Without MKL,
 * adaptive nearest-shift extraction covers unrestricted finite intervals.
 * Matrix assembly, constraint reduction and physical frequency scaling belong
 * to the caller. Repeated solves reuse the same shifted factorization.
 *
 * @see EigvalOpts
 * @author Finn Eggers
 * @date 27.10.2026
 */

#include "solve_eigval_cpu.h"
#include "solve_eigval_shiftinvert_op_general.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace fem::solver::detail {

std::vector<EigvalPair>
eigval_simple_cpu(const SparseMatrix& A, Index k, const EigvalOpts& opts) {
    switch (opts.mode) {
        case EigvalMode::Regular:
            return eigval_simple_regular_cpu(A, k, opts);
        case EigvalMode::ShiftInvert:
            return eigval_simple_shiftinvert_cpu(A, k, opts);
        default:
            logging::error(false,
                "Simple eigval problem supports only Regular or ShiftInvert");
            return {};
    }
}

std::vector<EigvalPair>
eigval_general_cpu(const SparseMatrix& A, const SparseMatrix& B, Index k, const EigvalOpts& opts) {
    switch (opts.mode) {
        case EigvalMode::ShiftInvert:
            return eigval_general_shiftinvert_cpu(A, B, k, opts);
        case EigvalMode::Buckling:
            return eigval_general_buckling_cpu(A, B, k, opts);
        case EigvalMode::Cayley:
            return eigval_general_cayley_cpu(A, B, k, opts);
        default:
            logging::error(false,
                "Generalized eigval problem supports only ShiftInvert, Buckling, or Cayley");
            return {};
    }
}


namespace {

/** @brief Small numerical tolerance for inclusive/exclusive interval endpoints. */
Precision boundary_margin(Precision value, const EigvalOpts& opts) {
    const Precision scale = std::max(std::abs(value), std::abs(Precision(opts.sigma)));
    return std::max(Precision(1e-10), Precision(128) * std::numeric_limits<Precision>::epsilon())
         * (scale == Precision(0) ? Precision(1) : scale);
}

/** @brief Retry a singular or unusable shifted factorization near its intended shift. */
Precision prepare_shift(ShiftInvertOpGeneral& op, Precision sigma, Precision delta,
                        Precision direction) {
    for (int attempt = 0; attempt < 4; ++attempt) {
        const Precision candidate = attempt == 0 ? sigma : sigma + direction * delta;
        logging::error(std::isfinite(candidate), "Eigenvalue range shift overflow");
        op.set_shift(candidate);
        try {
            op.factorize();
            return candidate;
        } catch (const std::runtime_error&) {
            if (attempt == 3) throw;
            logging::warning(false, "Eigenvalue range: shifted factorization failed; retrying nearby");
            if (attempt != 0) delta *= Precision(10);
        }
    }
    throw std::runtime_error("Eigenvalue range: unable to factorize shifted matrix");
}

/** @brief Keep the lowest physical eigenvalues inside the effective interval. */
std::vector<EigvalPair> finish_range(std::vector<EigvalPair> pairs, Precision lower,
                                    Precision upper, const EigvalRange& range) {
    pairs.erase(std::remove_if(pairs.begin(), pairs.end(),
        [=](const EigvalPair& pair) { return !(pair.value > lower && pair.value < upper); }),
        pairs.end());
    std::sort(pairs.begin(), pairs.end(),
        [](const EigvalPair& a, const EigvalPair& b) { return a.value < b.value; });
    if (range.max_count > 0 && static_cast<Index>(pairs.size()) > range.max_count) {
        if (range.upper)
            logging::warning(false, "Eigenfrequency interval contains more than ",
                range.max_count, " modes; retaining the lowest requested modes");
        pairs.resize(range.max_count);
    }
    return pairs;
}

} // namespace

/**
 * Extracts generalized modal eigenpairs within optional bounds.
 *
 * LargestAlge selects positive transformed eigenvalues first, i.e. the
 * physical eigenvalues immediately above the shift. MKL inertia counts
 * the candidates at the lower shift and upper bound before starting Lanczos.
 * A small shift offset may include modes below the requested lower endpoint;
 * these are filtered and the candidate count is increased if necessary.
 *
 * Without MKL an unbounded-count finite interval uses LargestMagn around
 * its midpoint. The nearest-shift search grows until its covered radius
 * extends beyond both endpoints. Count-limited searches use LargestAlge
 * when a lower bound exists, with one extra mode for a bounded-range warning.
 * For the normal lowest-frequency convention (no lower bound), retain the
 * caller's negative shift and LargestMagn.
 *
 * The inertia argument assumes a positive definite mass metric, as does
 * Spectra's generalized symmetric shift-invert iteration.
 */
std::vector<EigvalPair>
eigval_general_cpu(const SparseMatrix& A, const SparseMatrix& B, const EigvalRange& range,
                   const EigvalOpts& opts, bool* interval_unresolved) {
    using Sort = EigvalOpts::Sort;
    const Index n = A.rows();
    const bool has_lower = range.lower.has_value();
    const bool has_upper = range.upper.has_value();
    logging::error(opts.mode == EigvalMode::ShiftInvert && n > 0,
        "Generalized modal range requires ShiftInvert and a nonempty system");
    logging::error(range.max_count >= 0 && (range.max_count > 0 || has_upper),
        "Modal range requires a positive mode count or a finite upper bound");
    logging::error(std::isfinite(opts.sigma)
        && (!has_lower || std::isfinite(*range.lower))
        && (!has_upper || std::isfinite(*range.upper))
        && (!has_lower || !has_upper || *range.lower < *range.upper),
        "Invalid generalized eigenvalue range");

    // Preserve the established count-only path, including the negative shift
    // used for rigid-body modes.
    if (!has_lower && !has_upper) {
        EigvalOpts local = opts;
        local.sort = Sort::LargestMagn;
        if (range.max_count >= n) {
            local.sort = Sort::SmallestAlge;
            return eigval_general_dense_cpu(A, B, local);
        }
        auto pairs = eigval_general_cpu(A, B, range.max_count, local);
        return finish_range(std::move(pairs), -std::numeric_limits<Precision>::infinity(),
            std::numeric_limits<Precision>::infinity(), range);
    }

    const Precision infinity = std::numeric_limits<Precision>::infinity();
    // Do not contract a very narrow open interval out of existence.
    const Precision margin_limit = has_lower && has_upper
        ? (*range.upper / Precision(4) - *range.lower / Precision(4)) : infinity;
    const Precision lower = has_lower ? *range.lower + (range.inclusive ? -1 : 1)
        * std::min(boundary_margin(*range.lower, opts), margin_limit) : -infinity;
    const Precision upper = has_upper ? *range.upper + (range.inclusive ? 1 : -1)
        * std::min(boundary_margin(*range.upper, opts), margin_limit) : infinity;
    logging::error((!has_lower || std::isfinite(lower)) && (!has_upper || std::isfinite(upper)),
        "Eigenvalue range endpoint overflow");
    if (lower >= upper) return {};

    auto dense_or_unresolved = [&]() -> std::vector<EigvalPair> {
        if (n <= max_dense_eigval_size) {
            EigvalOpts local = opts;
            local.sort = Sort::SmallestAlge;
            return finish_range(eigval_general_dense_cpu(A, B, local), lower, upper, range);
        }
        if (interval_unresolved) {
            *interval_unresolved = true;
            return {};
        }
        throw std::runtime_error("Eigenvalue range coverage requires a full spectrum beyond the dense size limit");
    };

    // An extra valid mode proves that a bounded request needs truncation.
    Index goal = range.max_count == 0 ? n :
        std::min(n, range.max_count + Index(has_upper && range.max_count < n));
    if (n == 1 || (goal == n && range.max_count > 0 && n <= max_dense_eigval_size))
        return dense_or_unresolved();

    EigvalOpts local = opts;
    bool one_sided = has_lower;
#ifndef USE_MKL
    if (range.max_count == 0 && has_upper) one_sided = false;
#endif
    Precision sigma = Precision(opts.sigma);
    Precision offset = boundary_margin(sigma, opts);
    if (one_sided) {
        // Leave some separation even if the lower endpoint is an exact mode.
        offset = std::max(boundary_margin(lower, opts),
            Precision(1e-6) * std::max(std::abs(lower), std::abs(Precision(opts.sigma))));
        sigma = lower - offset;
    } else if (has_lower && has_upper) {
        sigma = std::midpoint(lower, upper);
        // Slightly displace the midpoint to avoid an exact central eigenvalue.
        // Coverage below is measured around the actual, possibly retried shift.
        offset = std::min(margin_limit / Precision(10),
            std::max(boundary_margin(sigma, opts),
                Precision(1e-6) * std::max(std::abs(sigma), std::abs(Precision(opts.sigma)))));
        sigma += offset;
    } else if (has_upper && sigma >= upper) {
        sigma = upper - boundary_margin(upper, opts);
        offset = boundary_margin(sigma, opts);
    }

    Index candidate_limit = n;
#ifdef USE_MKL
    Index below_upper = n;
    Precision counted_upper = upper;
    if (has_upper) {
        // Release this factorization before storing the lower factorization.
        try {
            ShiftInvertOpGeneral upper_op(A, B, upper);
            counted_upper = prepare_shift(upper_op, upper, boundary_margin(upper, opts), Precision(1));
            below_upper = upper_op.negative_eigenvalues();
        } catch (const std::runtime_error&) {
            if (n <= max_dense_eigval_size) return dense_or_unresolved();
            throw;
        }
        if (below_upper == 0) return {};
    }
#endif

    ShiftInvertOpGeneral op(A, B, sigma);
    try {
        sigma = prepare_shift(op, sigma, offset, Precision(-1));
    } catch (const std::runtime_error&) {
        if (n <= max_dense_eigval_size) return dense_or_unresolved();
        throw;
    }
    local.sigma = sigma;
    local.sort = one_sided ? Sort::LargestAlge : Sort::LargestMagn;

#ifdef USE_MKL
    if (one_sided) {
        // The shifted factorization is already available for Spectra.
        const Index below_shift = op.negative_eigenvalues();
        logging::error(below_upper >= below_shift, "Inconsistent modal interval inertia");
        candidate_limit = below_upper - below_shift;
    } else {
        candidate_limit = below_upper;
        // The lowest-mode convention assumes that the negative shift is
        // below the spectrum. Do not use a count to claim coverage otherwise.
        if (op.negative_eigenvalues() != 0) candidate_limit = n;
    }
    if (candidate_limit == 0) return {};

    // If inertia at the upper endpoint is reliable, do not request an
    // extra eigenvector merely to establish truncation. Once the first
    // valid mode has been found, all candidates between sigma and lower
    // are known from LargestAlge selection and can be subtracted.
    const bool inertia_can_warn = has_upper && counted_upper == upper &&
        (one_sided || op.negative_eigenvalues() == 0);
    if (inertia_can_warn && range.max_count > 0)
        goal = std::min(range.max_count, n);
#endif

    Index requested = range.max_count == 0
#ifdef USE_MKL
        ? candidate_limit
#else
        ? std::min<Index>(20, n)
#endif
        : std::min(goal, candidate_limit);

    for (;;) {
        if (requested >= n) return dense_or_unresolved();

        std::vector<EigvalPair> pairs;
        try {
            pairs = eigval_general_shiftinvert_cpu(op, B, requested, local);
        } catch (const std::runtime_error&) {
#ifndef USE_MKL
            // A one-sided search can struggle when there are fewer positive
            // transformed eigenvalues than requested. Small systems can be
            // solved exactly; otherwise switch to nearest-shift extraction.
            if (n <= max_dense_eigval_size) return dense_or_unresolved();
            if (one_sided) {
                one_sided = false;
                local.sort = Sort::LargestMagn;
                candidate_limit = n;
                logging::warning(false, "One-sided eigensolve failed; trying nearest-shift extraction");
                continue;
            }
#endif
            throw;
        }

        Index valid = 0;
        bool beyond_upper = false;
        bool below_shift = false;
        Precision radius = 0;
        for (const auto& pair : pairs) {
            valid += Index(pair.value > lower && pair.value < upper);
            beyond_upper = beyond_upper || pair.value >= upper;
            below_shift = below_shift || pair.value <= sigma;
            radius = std::max(radius, std::abs(pair.value - sigma));
        }

        // Successful LargestAlge selection contains the first modes above
        // sigma. A negative transformed mode proves that this side ran out.
        // For LargestMagn, an outer radius strictly covering the interval
        // proves coverage (subject to normal Lanczos convergence assumptions).
        const bool radius_covers = has_upper && radius > std::abs(upper - sigma)
            && (!has_lower || radius > std::abs(lower - sigma));
        const bool covered = one_sided ? (below_shift || beyond_upper) : radius_covers;
        // With a midpoint search and no lower-side ordering, a count alone
        // is not sufficient. Such searches are used only for unlimited ranges.
        const bool enough = range.max_count > 0 && valid >= goal
            && (one_sided || !has_lower || sigma <= lower);
        bool counted = false;
#ifdef USE_MKL
        // Every candidate counted by inertia has been requested. The
        // one-sided selection must contain all of them above sigma.
        if (one_sided && requested == candidate_limit) {
            const Index in_candidates = static_cast<Index>(std::count_if(pairs.begin(), pairs.end(),
                [=](const EigvalPair& pair) {
                    return pair.value > sigma && pair.value < counted_upper;
                }));
            logging::error(in_candidates == requested, "Modal eigensolve disagrees with shifted inertia");
            counted = true;
        } else if (!has_lower && candidate_limit < n && valid == candidate_limit) {
            counted = true;
        }
#endif
        if (enough || covered || counted) {
#ifdef USE_MKL
            if (inertia_can_warn && range.max_count > 0 && valid == range.max_count) {
                const Index skipped = has_lower ? static_cast<Index>(std::count_if(
                    pairs.begin(), pairs.end(), [=](const EigvalPair& pair) {
                        return pair.value > sigma && pair.value <= lower;
                    })) : 0;
                if (candidate_limit - skipped > range.max_count)
                    logging::warning(false, "Eigenfrequency interval contains more than ",
                        range.max_count, " modes; retaining the lowest requested modes");
            }
#endif
            return finish_range(std::move(pairs), lower, upper, range);
        }

        if (requested == n - 1) return dense_or_unresolved();
        // Increase the candidate count without changing the shift/factor.
        const Index limit = candidate_limit > requested ? candidate_limit : n;
        requested += std::min(requested, limit - requested);
    }
}

/** @brief Backward-compatible open interval used by native and harmonic callers. */
std::vector<EigvalPair>
eigval_general_cpu(const SparseMatrix& A, const SparseMatrix& B, Precision min_val, Precision max_val,
                   const EigvalOpts& opts, bool* interval_unresolved) {
    return eigval_general_cpu(A, B, EigvalRange{min_val, max_val, 0, false},
                              opts, interval_unresolved);
}

} // namespace fem::solver::detail
