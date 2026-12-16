#pragma once
#include "../nodes/add.h"

namespace fem::tensor_expression {

// All bilinear operations obey the same product rule:
// D(a * b) = (Da) * b + a * (Db).
//
// The operation defines its original operand and result shapes and the
// numerical contraction. Derivative axes are appended to those shapes.
// Owners records which operand carries each appended axis (1 = left,
// 2 = right). Mixed second derivatives retain the chronological order.
template<class Operation, class A, class B,
         class DerivativeAxes = Shape<>, class Owners = Shape<>>
constexpr auto bilinear(A, B);

template<class Operation, class A, class B, class DerivativeAxes, class Owners>
struct Bilinear : Node<append_shape<typename Operation::output, DerivativeAxes>, A, B> {
    using OutputShape = append_shape<typename Operation::output, DerivativeAxes>;
    using LeftShape = typename A::shape;
    using RightShape = typename B::shape;

    static_assert(DerivativeAxes::rank == Owners::rank);
    static_assert([] {
        for (Index owner : Owners::dims) {
            if (owner != 1 && owner != 2) return false;
        }
        return true;
    }());

    // Number of derivative components attached to one operand component.
    static constexpr Index operand_stride(Index owner) {
        Index stride = 1;
        for (Index axis = 0; axis < DerivativeAxes::rank; ++axis) {
            if (Owners::dims[axis] == owner) {
                stride *= DerivativeAxes::dims[axis];
            }
        }
        return stride;
    }

    static constexpr Index left_stride = operand_stride(1);
    static constexpr Index right_stride = operand_stride(2);
    static_assert(LeftShape::size == Operation::lhs::size * left_stride);
    static_assert(RightShape::size == Operation::rhs::size * right_stride);

    // Split a result derivative index into its left and right operand indices.
    static constexpr auto operand_indices(Index derivative_index) {
        std::array<Index, DerivativeAxes::rank> coordinates{};
        for (Index axis = DerivativeAxes::rank; axis-- > 0;) {
            coordinates[axis] = derivative_index % DerivativeAxes::dims[axis];
            derivative_index /= DerivativeAxes::dims[axis];
        }

        Index left = 0;
        Index right = 0;
        for (Index axis = 0; axis < DerivativeAxes::rank; ++axis) {
            if (Owners::dims[axis] == 1) {
                left = left * DerivativeAxes::dims[axis] + coordinates[axis];
            } else {
                right = right * DerivativeAxes::dims[axis] + coordinates[axis];
            }
        }
        return std::pair{left, right};
    }

    static constexpr auto eval(const Tensor<LeftShape>& a,
                               const Tensor<RightShape>& b) {
        Tensor<OutputShape> result;

        for (Index d = 0; d < DerivativeAxes::size; ++d) {
            const auto [left, right] = operand_indices(d);
            // The original mathematical contraction is unchanged.
            Operation::apply(
                [&](Index i) { return a[i * left_stride + left]; },
                [&](Index i) { return b[i * right_stride + right]; },
                [&](Index i, double value) {
                    result[i * DerivativeAxes::size + d] = value;
                }
            );
        }
        return result;
    }

    template<class V, Index... I>
    static constexpr auto product_rule(V v, std::index_sequence<I...>) {
        using NewAxes = append_shape<DerivativeAxes, typename V::shape>;
        // Append one ownership entry for every new derivative axis.
        using LeftOwners = append_shape<Owners, Shape<(I * 0 + 1)...>>;
        using RightOwners = append_shape<Owners, Shape<(I * 0 + 2)...>>;

        auto da = derivative(A{}, v);
        auto db = derivative(B{}, v);

        return bilinear<Operation, decltype(da), B, NewAxes, LeftOwners>(da, B{})
             + bilinear<Operation, A, decltype(db), NewAxes, RightOwners>(A{}, db);
    }

    template<class V>
    static constexpr auto diff(V v) {
        return product_rule(v, std::make_index_sequence<V::shape::rank>{});
    }
};

template<class Operation, class A, class B, class DerivativeAxes, class Owners>
constexpr auto bilinear(A, B) {
    if constexpr (is_zero<A> || is_zero<B>) {
        return zero<append_shape<typename Operation::output, DerivativeAxes>>();
    } else {
        return Bilinear<Operation, A, B, DerivativeAxes, Owners>{};
    }
}

} // namespace fem::tensor_expression
