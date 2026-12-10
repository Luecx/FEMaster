/**
 * @file axial_strain.cpp
 * @brief Implements the common storage of scalar axial strain measures.
 *
 * Component access applies equally to total strains, increments and variations.
 * Measure-specific construction lives in the derived types.
 *
 * @see axial_strain.h
 *
 * @author Finn Eggers
 * @date 09.10.2026
 */

#include "axial_strain.h"

namespace fem {

// Initialize the common scalar storage
AxialStrain::AxialStrain(Precision value)
    : value_(value) {}

// Access the only axial component through the component interface
Precision& AxialStrain::operator[](Component) {
    return value_;
}

Precision AxialStrain::operator[](Component) const {
    return value_;
}

// Access the scalar directly for constitutive evaluation
Precision AxialStrain::value() const {
    return value_;
}

Precision& AxialStrain::value() {
    return value_;
}

} // namespace fem
