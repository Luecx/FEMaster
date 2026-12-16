#pragma once
#include "../core/node.h"

namespace fem::tensor_expression {

namespace detail {

template<class L, class T>
struct Contains;

template<class... A, class T>
struct Contains<List<A...>, T> : std::bool_constant<(std::same_as<A, T> || ...)> {};

template<class L, class T>
struct Append;

template<class... A, class T>
struct Append<List<A...>, T> {
    using type = List<A..., T>;
};

// Postorder traversal: every child precedes its parent.
// An expression type already in Seen is not visited again.
template<class Seen, class T, bool Known = Contains<Seen, T>::value>
struct Visit;

template<class Seen, class Remaining>
struct VisitAll;

template<class Seen>
struct VisitAll<Seen, List<>> {
    using type = Seen;
};

template<class Seen, class T, class... Rest>
struct VisitAll<Seen, List<T, Rest...>> {
    using WithNode = typename Visit<Seen, T>::type;
    using type = typename VisitAll<WithNode, List<Rest...>>::type;
};

template<class Seen, class T>
struct Visit<Seen, T, true> {
    using type = Seen;
};

template<class Seen, class T>
struct Visit<Seen, T, false> {
    using WithChildren = typename VisitAll<Seen, typename T::children>::type;
    using type = typename Append<WithChildren, T>::type;
};

} // namespace detail

} // namespace fem::tensor_expression
