/**
 * @file    section_beam.cpp
 * @brief   Implements the beam section: instantiation and output.
 *
 * Contains the instance copy, which remaps the region and rotates the direction,
 * plus the logger and one-line string output of the section.
 *
 * @see     src/section/section_beam.h
 *
 * @author  Finn Eggers
 * @date    28.04.2026
 */

#include "section_beam.h"

#include "../core/logging.h"

#include <sstream>
#include <utility>

namespace fem {

/**
 * @brief Creates a copy of this beam section for one compiled model instance.
 *
 * The copy keeps the section id, material and profile. Because they are held by
 * shared pointers, material and profile are shared with the original, not
 * duplicated. Only the region and the orientation change. The region is replaced
 * by the instance's remapped element region. The direction vector is rotated
 * into the instance frame:
 *
 *     n1_instance = R * n1
 *
 * A translation does not change a direction, so it is ignored.
 *
 * @param region      Remapped element region of the instance.
 * @param rotation    Rotation matrix from the original into the instance frame.
 * @param translation Translation of the instance; unused for beam sections.
 * @return Section::Ptr New beam section assigned to the instance.
 */
Section::Ptr BeamSection::instantiate(model::ElementRegion::Ptr region,
                                      const Mat3&               rotation,
                                      const Vec3&               translation) const {
    // translation has no effect on a direction vector
    (void) translation;

    // shallow copy keeps id, material and profile
    auto copy        = std::make_shared<BeamSection>(*this);

    // assign the instance region and rotate the local y axis into the instance frame
    copy->region_    = std::move(region);
    copy->direction_ = rotation * direction_;
    return copy;
}

/**
 * @brief Writes the beam section to the logger.
 *
 * Prints one header line followed by the material, region and profile names and
 * the orientation vector n1 (local y axis). Missing references are shown as "-".
 */
void BeamSection::info() {
    // header and referenced objects by name
    logging::info(true, "BeamSection:");
    logging::info(true, "   Material: ", (material_ ? material_->name : "-"));
    logging::info(true, "   Region  : ", (region_   ? region_  ->name : "-"));
    logging::info(true, "   Profile : ", (profile_  ? profile_ ->name : "-"));

    // orientation of the local y axis
    logging::info(true, "   n1      : ", direction_.transpose());
}

/**
 * @brief Builds a compact one-line summary of the beam section.
 *
 * Contains the material name, the region name with its element count, the
 * profile name and the orientation vector n1. Missing references are shown as
 * "-", and a missing region is counted as 0 elements.
 *
 * @return std::string One-line summary, e.g.
 *         `BeamSection: material=STEEL, region=BEAMS (12), profile=IPE200, n1=[0 1 0]`.
 */
std::string BeamSection::str() const {
    std::ostringstream os;

    // referenced objects by name, region with element count
    os << "BeamSection: material="
       << (material_ ? material_->name   : std::string("-")) << ", region="
       << (region_   ? region_  ->name   : std::string("-")) << " ("
       << (region_   ? region_  ->size() : 0               ) << "), profile="
       << (profile_  ? profile_ ->name   : std::string("-")) << ", n1=["
       << direction_[0] << " "
       << direction_[1] << " "
       << direction_[2] << "]";

    return os.str();
}

} // namespace fem