/**
 * @file    section.h
 * @brief   Declares the base interface for FEM section definitions.
 *
 * Sections bind element regions to material data and provide type-specific
 * section properties for solids, shells, beams and trusses.
 *
 * @see     src/section/section.cpp
 * @see     src/section/section_solid.h
 * @see     src/section/section_shell.h
 * @see     src/section/section_beam.h
 * @see     src/section/section_truss.h
 *
 * @author  Finn Eggers
 * @date    28.04.2026
 */

#pragma once

#include "../core/castable.h"
#include "../core/indexable.h"
#include "../core/printable.h"
#include "../core/types_num.h"
#include "../data/region.h"
#include "../material/material.h"

#include <memory>
#include <string>

namespace fem {

/**
 * @struct Section
 * @brief  Abstract base class for FEM sections.
 *
 * Every concrete section owns the material-region pairing used by elements and
 * adds only the extra properties needed by that element family. Castable
 * provides mutable and const runtime access to concrete section types.
 *
 * Indexable assigns each section definition a unique positive id. Instance
 * copies created during model compilation keep this id, e.g. for the FRD
 * group field.
 */
struct Section : public fem::Printable, public Castable, public Indexable<Section> {
    // shared pointer alias
    using Ptr = std::shared_ptr<Section>;

    // material and element region the section is assigned to
    material::Material::Ptr   material_ = nullptr;
    model::ElementRegion::Ptr region_   = nullptr;

    // virtual destructor for deletion through the base pointer
    virtual ~Section() = default;

    // Writes the reference constitutive state of material point mp into state.
    // Material points without history leave the state untouched.
    virtual void initialize_material_state(Index mp, Precision* state) const;

    // Accumulated equivalent plastic strain stored in the state of material
    // point mp. Zero for material points without plastic history.
    virtual Precision equivalent_plastic_strain(Index mp, const Precision* state) const;

    // True if any material point of the section stores plastic history
    bool has_plasticity() const;

    // Free thermal strain alpha * (T - T0) at temperature T. Zero without thermal
    // expansion. Sections with several materials must share one expansion law.
    virtual Precision thermal_strain(Precision temperature) const;

    // Number of constitutive material points stored for every integration point.
    // The ELEMENT_MP layout uses this count below every integration point.
    // Layered sections integrate through the thickness.
    virtual Index num_mp_per_ip() const { return 1; }

    // Number of constitutive state values of material point mp. Sizes the
    // state of this material point in the model-wide material state layout.
    Index material_state_size(Index mp) const;

    // Copy of this section for one compiled instance. The copy keeps the section
    // id, targets the given compiled element region and places all spatial section
    // data rigidly according to x = R X + t. Material and other shared pointers are
    // shared with the original, not duplicated.
    virtual Ptr instantiate(
        model::ElementRegion::Ptr region,
        const Mat3&               rotation,
        const Vec3&               translation) const = 0;

    // Writes the section to the logger: type, referenced objects by name and the
    // type-specific properties.
    virtual void info() = 0;

    // Builds a compact one-line summary for short output and debugging. Contains
    // the section type, material, region and type-specific properties.
    std::string str() const override = 0;

protected:
    // Material owning the element-local material point mp. Single-material
    // sections use material_ everywhere, layered sections resolve the layer.
    virtual material::Material::Ptr material_at(Index mp) const;
};

} // namespace fem