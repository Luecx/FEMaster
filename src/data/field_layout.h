/**
 * @file    field_layout.h
 * @brief   Declares the nested index structure of model fields.
 *
 * A field layout describes how the rows of a field (its leaves) are grouped,
 * e.g. element -> integration point -> material point. Every level splits the
 * entries of the level above into a variable number of children, similar to the
 * row pointer of a CSR matrix. Leaves are numbered contiguously in tree order,
 * so all leaves below one entry form one consecutive range.
 *
 * Layouts are built once during model compilation and shared by all fields of
 * the same structure. Fields add the number of components per leaf, so one
 * layout serves fields with different component counts.
 *
 * @see     src/data/field_layout.cpp
 * @see     src/data/field.h
 *
 * @author  Finn Eggers
 * @date    21.12.2026
 */

#pragma once

#include "../core/types_num.h"

#include <memory>
#include <vector>

namespace fem {
namespace model {

/**
 * @class FieldLevel
 * @brief  One index level of a field layout.
 *
 * Inner levels store two arrays per entry. `offsets` holds the first leaf of
 * the entry relative to the first leaf of its parent, so a child view is a
 * subspan of its parent view without any global position. `children` holds the
 * CSR range of the entry's children on the next level: the children of entry e
 * are the entries [children[e], children[e + 1]).
 *
 * The lowest level contains the leaves themselves. Its entries need no arrays,
 * because a leaf is exactly one row and its local index is its offset.
 */
class FieldLevel {
public:
    // leaf level with the given number of entries
    explicit FieldLevel(Index size);

    // number of entries on this level and whether they are leaves
    [[nodiscard]] Index size   () const;
    [[nodiscard]] bool  is_leaf() const;

    // first leaf relative to the parent and CSR child range on the next level
    [[nodiscard]] Index offset     (Index entry) const;
    [[nodiscard]] Index child_begin(Index entry) const;
    [[nodiscard]] Index child_end  (Index entry) const;

private:
    friend class FieldLayout;

    // entries and, for inner levels, local leaf offsets and CSR child ranges
    Index              size_     = 0;
    std::vector<Index> offsets_  {};
    std::vector<Index> children_ {};
};

/**
 * @class FieldLayout
 * @brief  Nested index structure of a field from the outermost level to the leaves.
 *
 * A new layout has one level of leaves, e.g. one entry per element. `split()`
 * turns every leaf into an inner entry with a given number of children, so
 * `FieldLayout(elements).split(ips).split(mps)` describes element -> ip -> mp.
 * Entries may own no children; they then own no leaves either.
 *
 * Leaf offsets of inner levels depend on the complete structure below them and
 * are rebuilt after every split. Layouts are immutable once shared through Ptr.
 */
class FieldLayout {
public:
    // shared immutable layout
    using Ptr = std::shared_ptr<const FieldLayout>;

    // layout with one level of leaves
    explicit FieldLayout(Index entries);

    // splits every current leaf into counts[leaf] children
    FieldLayout& split(const std::vector<Index>& counts);

    // levels from the outermost (0) to the leaves (levels() - 1)
    [[nodiscard]] Index             levels()            const;
    [[nodiscard]] const FieldLevel& level (Index level) const;
    [[nodiscard]] Index             leaves()            const;

    // leaf range of an entry on the outermost level
    [[nodiscard]] Index leaf_begin(Index entry) const;
    [[nodiscard]] Index leaf_count(Index entry) const;

    // structural equality of all levels
    bool operator==(const FieldLayout& other) const;

private:
    std::vector<FieldLevel> levels_;
};

} // namespace model
} // namespace fem
