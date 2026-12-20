#pragma once
#include "../plan.h"
#include "../kernels.h"
#include <bit>
#include <cstdint>
#include <vector>
#include <type_traits>
#include "sparse_builder.h"

namespace fem::tensor_expression::detail {

template<class Definition>
consteval auto make_sparse_plan() {
    constexpr auto p=make_plan<Definition>();
    // There can be at most one recipe per logical component, so the global
    // hash table is always less than half full.
    using Builder=SparseBuilder<p.storage_size,term_capacity(p),max_terms_per_entry(p),2*p.storage_size+1>;
    // Keep forward coefficient analysis and backwards demand analysis separate
    // constexpr evaluations, rather than exhausting a single evaluator budget.
    constexpr auto raw=Builder(p).build();
    return Builder(p,raw).prune();
}

} // namespace fem::tensor_expression::detail
