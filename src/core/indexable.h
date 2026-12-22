/**
 * @file    indexable.h
 * @brief   Declares a CRTP base that assigns unique positive ids per type family.
 *
 * Each template argument has its own counter, so ids of different families
 * (sections, materials, ...) are independent. Copies keep the id of their
 * source, which lets compiled instance copies keep the id of the definition.
 *
 * @author  Finn Eggers
 * @date    21.12.2026
 */

#pragma once

#include "types_num.h"

namespace fem {

/**
 * @struct Indexable
 * @brief  Assigns a unique positive id to every new object of a type family.
 *
 * The template argument selects the counter. Derived classes of the family pass
 * the family's base type, e.g. `struct Section : Indexable<Section>`, so that
 * BeamSection and ShellSection share one counter. Ids start at 1. Copy
 * construction copies the id, only default construction creates a new one.
 *
 * @tparam T Type family that owns the counter.
 */
template<typename T>
struct Indexable {
    // positive id, kept by copies
    Index id_ = create_id();

    // Creates the next id of this family, starting at 1. Not thread-safe, ids
    // are only created during model setup.
    static Index create_id() {
        static Index next_id = 0;
        return ++next_id;
    }
};

} // namespace fem