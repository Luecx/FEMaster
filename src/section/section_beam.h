/**
 * @file    section_beam.h
 * @brief   Declares the beam section, which assigns a material, a cross-section
 *          profile and an orientation to a set of beam elements.
 *
 * The beam section links beam elements to a `Profile` that holds the
 * cross-section values (area, second moments of area, torsion constant).
 * It also stores the orientation vector that fixes the local axes of the
 * section.
 *
 * @see     src/section/section_beam.cpp
 * @see     src/section/profile.h
 *
 * @author  Finn Eggers
 * @date    28.04.2026
 */
#pragma once

#include "section.h"
#include "profile.h"

#include "../core/types_eig.h"

namespace fem {
/**
 * @struct BeamSection
 * @brief Section definition for beam elements.
 */
struct BeamSection : Section {
    using Ptr = std::shared_ptr<BeamSection>; ///< Shared pointer alias for beam sections.

    // orientation of the beams local y axis in the global coordinate system
    // may be projected onto the local yz-plane.
    Vec3 direction_ = Vec3::Zero();

    // profile properties of the beam section
    Profile::Ptr profile_  = nullptr;

    // Creates a copy of this section for a model instance. The copy is assigned to
    // the given region, which is the instance's remapped element region. The direction
    // vector is rotated into the instance frame. The translation is ignored because a
    // direction does not move with a shift. Profile and material are shared, not copied.
    Section::Ptr instantiate(
        model::ElementRegion::Ptr region,
        const Mat3&               rotation,
        const Vec3&               translation) const override;

    // Writes the beam section to the logger: material, region, profile with its
    // cross-section values (area, second moments of area, torsion constant) and
    // the orientation vector.
    void info() override;

    // Builds a compact one-line summary of the section for short output and
    // debugging. Contains the material, region, profile name and direction.
    std::string str() const override;
};
} // namespace fem
