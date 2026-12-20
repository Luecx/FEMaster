#pragma once
#include "operation.h"
#include "../shape.h"

namespace fem::tensor_expression {

constexpr bool is_bilinear(Operation op) {
    return op == Operation::hadamard || op == Operation::matmul ||
           op == Operation::dot || op == Operation::outer ||
           op == Operation::cross || op == Operation::cofactor;
}

constexpr Dimensions bilinear_shape(Operation op, Dimensions a, Dimensions b) {
    if (op == Operation::hadamard) {
        if (a.rank && b.rank && !(a == b)) throw std::logic_error("hadamard shape mismatch");
        return a.rank ? a : b;
    }
    if (op == Operation::matmul) {
        if (a.rank != 2 || (b.rank != 1 && b.rank != 2) || a.dims[1] != b.dims[0])
            throw std::logic_error("matmul shape mismatch");
        auto result = vector_shape(a.dims[0]);
        if (b.rank == 2) result.push(b.dims[1]);
        return result;
    }
    if (op == Operation::dot) {
        if (!(a == b)) throw std::logic_error("dot shape mismatch");
        return {};
    }
    if (op == Operation::outer) return append(a, b);
    if (op == Operation::cross) {
        if (!(a == dimensions<Shape<3>>()) || !(a == b)) throw std::logic_error("cross shape mismatch");
        return a;
    }
    if (op == Operation::cofactor) {
        if (!(a == dimensions<Shape<3,3>>()) || !(a == b)) throw std::logic_error("cofactor shape mismatch");
        return a;
    }
    throw std::logic_error("not a bilinear operation");
}

} // namespace fem::tensor_expression
