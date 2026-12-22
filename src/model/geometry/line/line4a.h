/**
 * @file line4a.h
 * @brief Declares the four-node cubic line element on [-1,1].
 */

#pragma once

#include "line.h"

namespace fem::model {

struct Line4A : public Line<4, MINUS_ONE_TO_ONE> {
    using Line<4, MINUS_ONE_TO_ONE>::Line;

    LinePtr copy() const override { return std::make_shared<Line4A>(*this); }

    StaticMatrix<4, 1> _shape_function(Precision r) const override;
    StaticMatrix<4, 1> shape_derivative(Precision r) const override;
    StaticMatrix<4, 1> shape_second_derivative(Precision r) const override;
};

} // namespace fem::model
