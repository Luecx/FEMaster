/**
 * @file axial_strain.h
 * @brief Declares the common storage of scalar axial strain measures.
 *
 * `AxialStrain` stores the single normal-strain component used by truss and
 * axial material paths. The concrete strain measure is carried by derived
 * types such as `AxialStrainGreenLagrange`, mirroring how `AxialStressPK2` and
 * `AxialStressCauchy` extend `AxialStress`.
 *
 * @see axial_strain.cpp
 * @see axial_strain_green_lagrange.h
 *
 * @author Finn Eggers
 * @date 09.10.2026
 */

#pragma once

#include "../../core/types_num.h"

namespace fem {

/**
 * @brief Common scalar storage of an axial strain in the member direction.
 *
 * Stores a total strain, or an increment/variation, with identical component
 * access. The caller distinguishes these roles. The scalar is owned by value,
 * initialized to zero, and carries no material history.
 */
struct AxialStrain {
    // Named access to the single available strain component
    enum class Component : Index {
        XX = 0
    };

    // Constructs a zero axial strain
    AxialStrain() = default;

    // Constructs an axial strain from its scalar value
    explicit AxialStrain(Precision value);

    // Returns the selected component by mutable or constant access
    Precision& operator[](Component component);
    Precision  operator[](Component component) const;

    // Returns the scalar strain value by constant or mutable access
    [[nodiscard]] Precision  value() const;
    [[nodiscard]] Precision& value();

protected:
    // Total axial strain or its increment/variation
    Precision value_{};
};

} // namespace fem
