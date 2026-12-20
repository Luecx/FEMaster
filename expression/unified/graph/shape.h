#pragma once
#include "../core/append_shape.h"
#include <stdexcept>

namespace fem::tensor_expression {

using NodeId = Index;
inline constexpr NodeId invalid_node = static_cast<NodeId>(-1);

// Value representation of a shape, used only while compiling the graph.
struct Dimensions {
    static constexpr Index max_rank = 12;
    std::array<Index, max_rank> dims{};
    Index rank = 0;

    constexpr Index size() const {
        Index n = 1;
        for (Index i = 0; i < rank; ++i) n *= dims[i];
        return n;
    }

    constexpr void push(Index n) {
        if (rank == max_rank || n == 0) throw std::logic_error("invalid tensor rank or dimension");
        dims[rank++] = n;
    }

    constexpr bool operator==(const Dimensions&) const = default;
};

template<class S>
constexpr Dimensions dimensions() {
    Dimensions result;
    for (auto n : S::dims) result.push(n);
    return result;
}

constexpr Dimensions append(Dimensions a, Dimensions b) {
    for (Index i = 0; i < b.rank; ++i) a.push(b.dims[i]);
    return a;
}

constexpr Dimensions vector_shape(Index n) {
    Dimensions result;
    result.push(n);
    return result;
}

} // namespace fem::tensor_expression
