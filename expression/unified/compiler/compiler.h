#pragma once
#include <tuple>
#include <stdexcept>
#include "graph.h"

namespace fem::tensor_expression {

template<class... V> struct Inputs {};
template<class... E> struct Outputs {};

template<Expr... V> constexpr auto inputs(V...) { return Inputs<V...>{}; }
template<Expr... E> constexpr auto outputs(E...) { return Outputs<E...>{}; }

namespace detail {
// Each node owns a fixed-size tensor. The expression type identifies its slot.
template<class T>
struct Slot {
    Tensor<typename T::shape> value;
};

template<class L>
struct Storage;

template<class... T>
struct Storage<List<T...>> {
    using type = std::tuple<Slot<T>...>;
    static constexpr Index count = sizeof...(T);
};
} // namespace detail

template<class I, class O>
class Kernel;

template<class... V, class... E>
class Kernel<Inputs<V...>, Outputs<E...>> {
    static_assert(sizeof...(E) > 0);
    static_assert([] {
        constexpr std::array<Index, sizeof...(V)> ids{V::id...};
        for (Index i = 0; i < ids.size(); ++i) {
            for (Index j = 0; j < i; ++j) {
                if (ids[i] == ids[j]) return false;
            }
        }
        return true;
    }(), "duplicate variable ID");

    using Nodes = typename detail::VisitAll<List<V...>, List<E...>>::type;
    typename detail::Storage<Nodes>::type storage_;
    std::array<bool, sizeof...(V)> bound_{};
    bool valid_ = false;

    template<class T>
    auto& value() {
        return std::get<detail::Slot<T>>(storage_).value;
    }

    template<class T>
    const auto& value() const {
        return std::get<detail::Slot<T>>(storage_).value;
    }

    template<class T, class... C>
    void compute(List<C...>) {
        value<T>() = T::eval(value<C>()...);
    }

    template<class T>
    void run() {
        if constexpr (requires { T::id; }) {
            static_assert((std::same_as<T, V> || ...), "unregistered variable");
        } else {
            compute<T>(typename T::children{});
        }
    }

    template<class... T>
    void evaluate_all(List<T...>) {
        (run<T>(), ...);
    }

public:
    static constexpr Index graph_nodes = detail::Storage<Nodes>::count;

    template<class T>
    void bind(T, const Tensor<typename T::shape>& x) {
        static_assert((std::same_as<T, V> || ...));
        value<T>() = x;
        Index i = 0;
        ((bound_[i] = bound_[i] || std::same_as<T, V>, ++i), ...);
        valid_ = false;
    }

    void evaluate() {
        for (bool bound : bound_) {
            if (!bound) throw std::logic_error("unbound input");
        }
        evaluate_all(Nodes{});
        valid_ = true;
    }

    template<class T>
    const auto& get(T) const {
        static_assert((std::same_as<T, E> || ...));
        if (!valid_) throw std::logic_error("evaluate first");
        return value<T>();
    }
};

template<class... V, class... E>
auto compile(Inputs<V...>, Outputs<E...>) {
    return Kernel<Inputs<V...>, Outputs<E...>>{};
}

} // namespace fem::tensor_expression
