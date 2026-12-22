/**
 * @file    field_layout.cpp
 * @brief   Implements the nested index structure of model fields.
 *
 * Contains the construction of layouts by successive splitting of their leaves
 * and the rebuilding of the local leaf offsets of all inner levels.
 *
 * @see     src/data/field_layout.h
 *
 * @author  Finn Eggers
 * @date    21.12.2026
 */

#include "field_layout.h"

#include "../core/logging.h"

namespace fem {
namespace model {

/**
 * @brief Creates a leaf level with the given number of entries.
 *
 * Leaf levels store no arrays. They become inner levels when their layout is
 * split, which fills offsets and child ranges.
 *
 * @param size Number of entries on this level.
 */
FieldLevel::FieldLevel(Index size)
    : size_(size) {
    logging::error(size >= 0,
        "FieldLevel: size must not be negative");
}

/**
 * @brief Returns the number of entries on this level.
 *
 * Counts all entries of the level, independent of their parents.
 *
 * @return Index Number of entries.
 */
Index FieldLevel::size() const {
    return size_;
}

/**
 * @brief Checks whether the entries of this level are leaves.
 *
 * Only the lowest level of a layout is a leaf level. Leaves have no children.
 *
 * @return bool True if the level stores no child ranges.
 */
bool FieldLevel::is_leaf() const {
    return children_.empty();
}

/**
 * @brief Returns the first leaf of an entry relative to its parent.
 *
 * Leaf offsets are local: the first child of every parent starts at zero. On a
 * leaf level the offset of a leaf equals its local index, which the caller
 * knows, so only inner levels store offsets.
 *
 * @param entry Entry on this level.
 * @return Index First leaf of the entry, counted from the parent's first leaf.
 */
Index FieldLevel::offset(Index entry) const {
    logging::error(!is_leaf(),
        "FieldLevel: leaf entries store no offsets");
    logging::error(entry >= 0 && entry < size_,
        "FieldLevel: entry ", entry, " is outside the level of size ", size_);
    return offsets_[entry];
}

/**
 * @brief Returns the first child of an entry on the next level.
 *
 * Children of consecutive entries are consecutive, so the child ranges form a
 * CSR row pointer with size() + 1 values.
 *
 * @param entry Entry on this level.
 * @return Index First child on the next level.
 */
Index FieldLevel::child_begin(Index entry) const {
    logging::error(!is_leaf(),
        "FieldLevel: leaf entries have no children");
    logging::error(entry >= 0 && entry < size_,
        "FieldLevel: entry ", entry, " is outside the level of size ", size_);
    return children_[entry];
}

/**
 * @brief Returns the end of the child range of an entry on the next level.
 *
 * The range [child_begin(entry), child_end(entry)) may be empty.
 *
 * @param entry Entry on this level.
 * @return Index One past the last child on the next level.
 */
Index FieldLevel::child_end(Index entry) const {
    logging::error(!is_leaf(),
        "FieldLevel: leaf entries have no children");
    logging::error(entry >= 0 && entry < size_,
        "FieldLevel: entry ", entry, " is outside the level of size ", size_);
    return children_[entry + 1];
}

/**
 * @brief Creates a layout with one level of leaves.
 *
 * Every entry is one row. Further levels are added by split().
 *
 * @param entries Number of entries on the outermost level.
 */
FieldLayout::FieldLayout(Index entries) {
    levels_.emplace_back(entries);
}

/**
 * @brief Splits every current leaf into a given number of children.
 *
 * The current leaf level becomes an inner level whose CSR child ranges are the
 * prefix sums of the counts,
 *
 *     children[e + 1] = children[e] + counts[e],
 *
 * and a new leaf level with sum(counts) entries is appended. Because leaf
 * offsets are measured in leaves, the offsets of all inner levels change and
 * are rebuilt bottom-up: every entry owns the sum of the leaves of its
 * children, and its offset is the sum of the leaves of its preceding siblings.
 *
 * @param counts Number of children of every current leaf, may contain zeros.
 * @return FieldLayout& This layout for chaining.
 */
FieldLayout& FieldLayout::split(const std::vector<Index>& counts) {
    FieldLevel& parent = levels_.back();

    logging::error(static_cast<Index>(counts.size()) == parent.size_,
        "FieldLayout: split requires ", parent.size_, " counts, got ", counts.size());

    // CSR child ranges of the former leaves
    parent.children_.assign(parent.size_ + 1, 0);
    for (Index entry = 0; entry < parent.size_; ++entry) {
        logging::error(counts[entry] >= 0,
            "FieldLayout: negative child count at entry ", entry);
        parent.children_[entry + 1] = parent.children_[entry] + counts[entry];
    }

    // new leaf level below the former leaves
    levels_.emplace_back(parent.children_.back());

    // leaves owned by every entry, starting with one per leaf
    std::vector<Index> leaf_counts(levels_.back().size_, 1);

    // rebuild the local leaf offsets of all inner levels bottom-up
    for (Index k = levels() - 2; k >= 0; --k) {
        FieldLevel&        level = levels_[k];
        std::vector<Index> level_counts(level.size_, 0);

        // leaves of an entry are the leaves of its children
        for (Index entry = 0; entry < level.size_; ++entry) {
            for (Index child = level.children_[entry]; child < level.children_[entry + 1]; ++child) {
                level_counts[entry] += leaf_counts[child];
            }
        }

        // offsets restart at zero for the children of every parent; the
        // outermost level has the root as its only parent
        level.offsets_.assign(level.size_, 0);
        const Index parents = k == 0 ? 1 : levels_[k - 1].size_;
        for (Index p = 0; p < parents; ++p) {
            const Index begin = k == 0 ? 0           : levels_[k - 1].children_[p];
            const Index end   = k == 0 ? level.size_ : levels_[k - 1].children_[p + 1];

            Index offset = 0;
            for (Index entry = begin; entry < end; ++entry) {
                level.offsets_[entry] = offset;
                offset               += level_counts[entry];
            }
        }

        leaf_counts = std::move(level_counts);
    }

    return *this;
}

/**
 * @brief Returns the number of levels including the leaf level.
 *
 * A layout without splits has one level.
 *
 * @return Index Number of levels.
 */
Index FieldLayout::levels() const {
    return static_cast<Index>(levels_.size());
}

/**
 * @brief Returns one level of the layout.
 *
 * Level 0 is the outermost level, levels() - 1 the leaf level.
 *
 * @param level Level index.
 * @return const FieldLevel& Requested level.
 */
const FieldLevel& FieldLayout::level(Index level) const {
    logging::error(level >= 0 && level < levels(),
        "FieldLayout: level ", level, " is outside the layout with ", levels(), " levels");
    return levels_[level];
}

/**
 * @brief Returns the total number of leaves.
 *
 * Leaves are the rows of every field using this layout.
 *
 * @return Index Number of entries on the leaf level.
 */
Index FieldLayout::leaves() const {
    return levels_.back().size_;
}

/**
 * @brief Returns the first leaf of an entry on the outermost level.
 *
 * The outermost level has the root as its parent, so its local offsets are
 * global leaf positions. Without splits every entry is its own leaf.
 *
 * @param entry Entry on level 0.
 * @return Index Global index of the first leaf below the entry.
 */
Index FieldLayout::leaf_begin(Index entry) const {
    const FieldLevel& top = levels_.front();
    logging::error(entry >= 0 && entry < top.size_,
        "FieldLayout: entry ", entry, " is outside the outermost level of size ", top.size_);

    return top.is_leaf() ? entry : top.offsets_[entry];
}

/**
 * @brief Returns the number of leaves below an entry on the outermost level.
 *
 * The range ends at the first leaf of the next entry, or at the total number of
 * leaves for the last entry.
 *
 * @param entry Entry on level 0.
 * @return Index Number of leaves below the entry.
 */
Index FieldLayout::leaf_count(Index entry) const {
    const FieldLevel& top = levels_.front();
    if (top.is_leaf()) return 1;

    const Index end = entry + 1 < top.size_ ? top.offsets_[entry + 1] : leaves();
    return end - leaf_begin(entry);
}

/**
 * @brief Compares two layouts level by level.
 *
 * Layouts are equal if all levels have the same sizes, offsets and child
 * ranges. Fields with equal layouts and component counts are compatible for
 * componentwise arithmetic.
 *
 * @param other Layout to compare with.
 * @return bool True if both layouts describe the same structure.
 */
bool FieldLayout::operator==(const FieldLayout& other) const {
    if (this == &other) return true;
    if (levels() != other.levels()) return false;

    for (Index k = 0; k < levels(); ++k) {
        const FieldLevel& a = levels_[k];
        const FieldLevel& b = other.levels_[k];
        if (a.size_ != b.size_ || a.offsets_ != b.offsets_ || a.children_ != b.children_) return false;
    }
    return true;
}

} // namespace model
} // namespace fem
