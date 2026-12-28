/**
 * @file field.h
 * @brief Defines owned dense numerical storage and model-domain field metadata.
 *
 * The model-data subsystem stores field values in contiguous row-major order.
 * FieldMatrix manages dimensions, scalar storage and bounds-checked access.
 * Field adds a name, entity domain, a shared FieldLayout describing how its rows
 * are grouped, views on parts of that layout and componentwise arithmetic. Model compilation and result recovery determine row meaning,
 * physical units, tensor conventions and coordinate bases.
 *
 * FieldDomain identifies the association of each row; it does not perform
 * identifier remapping. Field is independent of fem::Namable and owns mutable
 * metadata together with its numerical storage.
 *
 * @see FieldMatrix
 * @see FieldLayout
 * @see BasicFieldView
 * @see Field
 * @see FieldDomain
 * @see ModelData
 *
 * @author Finn Eggers
 * @date 05.10.2026
 */

#pragma once

#include "../core/logging.h"
#include "../core/types_eig.h"
#include "field_layout.h"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <string>
#include <vector>

namespace fem {
namespace model {

struct ModelData;

/**
 * @brief Identifies the entity layout represented by numerical field rows.
 *
 * Domains distinguish nodes, elements and element-local nodes, integration points
 * or material points. Dense row ordering and global offsets are assigned by model
 * compilation; this tag alone does not identify the referenced entity or basis.
 */
enum class FieldDomain : std::uint8_t {
    // Unspecified row association.
    UNKNOWN,
    // One row per model node.
    NODE,
    // One row per model element.
    ELEMENT,
    // Rows for element-local nodes in the layout [element, node].
    ELEMENT_NODAL,
    // Rows for element integration points in the layout [element, ip].
    ELEMENT_IP,
    // Rows for material points in the layout [element, ip, mp].
    ELEMENT_MP
};

/**
 * @class BasicFieldView
 * @brief Non-owning view on the part of a field below a fixed index prefix.
 *
 * A view addresses the leaves below one entry of the field layout together with
 * their components, e.g. all integration points of one element. `view[i]`
 * descends to child i and returns a view of the same kind, whose values are a
 * subspan of this view. Leaf offsets in the layout are local to their parent,
 * so no global row position is involved.
 *
 * The view of a single leaf exposes its components through `view(c)`. Views on
 * the leaf level expose `view(i, c)` for component c of leaf i. The field must
 * outlive the view and retain its storage. An empty view denotes an unrequested
 * output.
 *
 * @tparam T Precision for writable or const Precision for read-only views.
 */
template<typename T>
class BasicFieldView {
public:
    // empty view
    BasicFieldView() = default;

    // view on entries [first, first + size) of a layout level with the given values
    BasicFieldView(
        std::span<T>       values,
        FieldDomain        domain,
        const FieldLayout* layout,
        Index              level,
        Index              first,
        Index              size,
        Index              components)
        : values_    (values),
          domain_    (domain),
          layout_    (layout),
          level_     (level),
          first_     (first),
          size_      (size),
          components_(components) {}

    // writable views convert to read-only views
    operator BasicFieldView<const T>() const {
        return {values_, domain_, layout_, level_, first_, size_, components_};
    }

    // true if the view addresses storage
    explicit operator bool() const { return !values_.empty(); }

    // entries of this view, components per leaf and leaves below this view
    [[nodiscard]] Index size      () const { return size_; }
    [[nodiscard]] Index components() const { return components_; }
    [[nodiscard]] Index leaves    () const { return static_cast<Index>(values_.size()) / components_; }

    // domain of the viewed field and contiguous values below this view
    [[nodiscard]] FieldDomain  domain() const { return domain_; }
    [[nodiscard]] std::span<T> values() const { return values_; }
    [[nodiscard]] T*           data  () const { return values_.data(); }

    // Descends to entry i of this view. The child covers the leaves from its
    // local offset up to the offset of the next sibling or the end of this view.
    BasicFieldView operator[](Index i) const {
        logging::error(i >= 0 && i < size_,
            "FieldView: entry ", i, " is outside the view of size ", size_);

        // the leaf level has no arrays, a leaf is its own single-leaf view
        const FieldLevel& level = layout_->level(level_);
        if (level.is_leaf()) {
            return {values_.subspan(static_cast<std::size_t>(i * components_), static_cast<std::size_t>(components_)),
                    domain_, layout_, level_ + 1, 0, 0, components_};
        }

        // leaf range of the child relative to this view
        const Index entry = first_ + i;
        const Index begin = level.offset(entry);
        const Index end   = i + 1 < size_ ? level.offset(entry + 1) : leaves();

        // children of the child on the next level
        const Index child_first = level.child_begin(entry);
        const Index child_size  = level.child_end(entry) - child_first;

        return {values_.subspan(static_cast<std::size_t>(begin * components_),
                                static_cast<std::size_t>((end - begin) * components_)),
                domain_, layout_, level_ + 1, child_first, child_size, components_};
    }

    // component c of a single-leaf view
    T& operator()(Index c) const {
        logging::error(size_ == 0 && leaves() == 1,
            "FieldView: component access requires a single-leaf view");
        logging::error(c >= 0 && c < components_,
            "FieldView: component ", c, " is outside the view");
        return values_[static_cast<std::size_t>(c)];
    }

    // component c of leaf i of a view on the leaf level
    T& operator()(Index i, Index c) const {
        logging::error(layout_->level(level_).is_leaf(),
            "FieldView: leaf access requires a view on the leaf level");
        logging::error(i >= 0 && i < size_,
            "FieldView: leaf ", i, " is outside the view of size ", size_);
        logging::error(c >= 0 && c < components_,
            "FieldView: component ", c, " is outside the view");
        return values_[static_cast<std::size_t>(i * components_ + c)];
    }

private:
    std::span<T>       values_     {};
    FieldDomain        domain_     = FieldDomain::UNKNOWN;
    const FieldLayout* layout_     = nullptr;
    Index              level_      = 0;
    Index              first_      = 0;
    Index              size_       = 0;
    Index              components_ = 1;
};

using FieldView      = BasicFieldView<Precision>;
using ConstFieldView = BasicFieldView<const Precision>;

/**
 * @brief Owns a dense row-major matrix of Precision scalar values.
 *
 * Storage uses offset(row, col) = row * cols + col. Sized construction allocates
 * zero-initialized values; the default object is an empty matrix. Dimensions use
 * the signed Index type, and callers must ensure their product fits storage
 * size and available memory. Indexing checks both bounds through logging.
 *
 * Copies own independent scalar vectors. data() exposes non-owning contiguous
 * pointers whose lifetime follows the storage; assignment or object destruction
 * can invalidate them. Fill operations modify only values, and finite-value
 * queries distinguish empty/all-nonfinite storage from at least one finite value.
 * Physical interpretation, entity layout and tensor operations belong to Field
 * and its consumers rather than to this storage abstraction.
 */
class FieldMatrix {
public:
    // Constructs an empty matrix
    FieldMatrix() = default;

    // Constructs a zero-initialized matrix with the given dimensions
    FieldMatrix(Index rows, Index cols);

    // Returns the matrix dimensions
    [[nodiscard]] Index rows() const;
    [[nodiscard]] Index cols() const;

    // Returns the total number of stored scalar values
    [[nodiscard]] Index size() const;

    // Returns a matrix entry by mutable or constant access
    Precision& operator()(Index row, Index col);
    Precision  operator()(Index row, Index col) const;

    // Non-owning access to contiguous row-major values, valid while storage is retained.
    [[nodiscard]] Precision*       data();
    [[nodiscard]] const Precision* data() const;

    // Initializes all stored values
    void set_zero();
    void set_ones();
    void fill_nan();

    // Returns whether at least one stored value is finite
    [[nodiscard]] bool has_any_finite() const;

private:
    // Converts a checked matrix index into a flat storage index
    [[nodiscard]] Index offset(Index row, Index col) const;

    // Persistent dimensions and owned contiguous row-major scalar storage.
    Index                  rows_{};
    Index                  cols_{};
    std::vector<Precision> data_{};
};

/**
 * @brief Owns named numerical values associated with a compiled model domain.
 *
 * The rows of a field are the leaves of its layout, and every row holds the
 * same number of components in contiguous row-major order. The layout is shared
 * with all fields of the same structure, e.g. all ELEMENT_IP fields of a model,
 * and is never copied. Fields constructed from a row count get a flat layout
 * with one level. Sized construction requires a positive component count and
 * initializes values to zero; layouts without leaves give empty fields. Default
 * construction gives an empty field with UNKNOWN domain. Copies deep-copy
 * numerical storage, while Ptr supplies optional shared ownership of a Field.
 *
 * `view(entry)` returns the part of the field below one entry of the outermost
 * layout level, e.g. one element, and allows descending further with `[]`.
 *
 * Domain, layout and components must agree for componentwise field arithmetic;
 * names, units, component meaning and coordinate bases are not compared.
 * Multiplication/division are componentwise operations, not tensor products or
 * matrix solves. Operations modify this field in place and retain its metadata.
 * Division checks exact zero denominators; field division can update earlier
 * entries before a later failure.
 *
 * Scalar access requires one component. row_vec3()/row_vec6() copy the leading
 * components without reordering or changing basis. Despite its name, is_nan()
 * reports all nonfinite values, including infinities. Raw data pointers expose
 * storage without ownership and require the Field to remain alive.
 */
struct Field {
    // Optional shared ownership of the complete field and its owned values.
    using Ptr = std::shared_ptr<Field>;

    // Mutable identifier and semantic association of rows with model entities.
    std::string name{};
    FieldDomain domain{FieldDomain::UNKNOWN};

    // Owned values with offset(row, component) = row * components + component.
    FieldMatrix values{};

    // Constructs an empty field
    Field() = default;

    // Constructs an allocated field with a flat layout of row_count rows
    Field(
        std::string field_name,
        FieldDomain field_domain,
        Index       row_count,
        Index       component_count);

    // Constructs an allocated field with one row per leaf of a shared layout
    Field(
        std::string      field_name,
        FieldDomain      field_domain,
        FieldLayout::Ptr field_layout,
        Index            component_count);

    // rows (layout leaves), components per row and the shared layout
    [[nodiscard]] Index                   rows      () const;
    [[nodiscard]] Index                   components() const;
    [[nodiscard]] const FieldLayout::Ptr& layout    () const;

    // Empty fields have no numerical rows; a zero-valued field is still present.
    [[nodiscard]] bool empty() const { return rows() == 0; }
    [[nodiscard]] explicit operator bool() const { return !empty(); }

    // Creates independent storage with this field's domain and dimensions.
    [[nodiscard]] Field zeros_like(std::string field_name) const;
    [[nodiscard]] Field nan_like(std::string field_name) const;

    // Returns a field component by mutable or constant access
    Precision& operator()(Index row, Index component);
    Precision  operator()(Index row, Index component) const;

    // Returns a scalar field value
    Precision& operator()(Index row);
    Precision  operator()(Index row) const;

    // Returns the contiguous row-major storage
    [[nodiscard]] Precision*       data();
    [[nodiscard]] const Precision* data() const;

    // View on the complete field or on one entry of the outermost layout level;
    // temporaries cannot be viewed
    [[nodiscard]] FieldView      view()            &;
    [[nodiscard]] ConstFieldView view()            const &;
                  ConstFieldView view()            const && = delete;
    [[nodiscard]] FieldView      view(Index entry) &;
    [[nodiscard]] ConstFieldView view(Index entry) const &;
                  ConstFieldView view(Index entry) const && = delete;

    // Initializes all field values
    void set_zero();
    void set_ones();
    void fill_nan();

    // Returns whether at least one field value is finite
    [[nodiscard]] bool has_any_finite() const;

    // True for a completely finite row; false for a completely unwritten (NaN)
    // row. Rejects partially written rows and infinite numerical values.
    [[nodiscard]] bool has_valid_row(Index row) const;

    // True if every component of the checked row is NaN (not infinity).
    [[nodiscard]] bool is_nan_row(Index row) const;

    // Detect NaN or infinity at a checked row/component index.
    [[nodiscard]] bool is_nan(Index row, Index component) const;

    // Validates that every stored component is finite and identifies invalid
    // rows and components through the supplied diagnostic label.
    void check_finite(const std::string& label) const;

    // Extrapolate or average complete ELEMENT_IP blocks using element operators.
    // Missing values or unsupported operators leave the target rows undefined.
    [[nodiscard]] Field ip_extrapolate(const ModelData&   model_data,
                                       const std::string& target_name = {}) const;
    [[nodiscard]] Field ip_avg        (const ModelData&   model_data,
                                       const std::string& target_name = {}) const;

    // Average or sum valid ELEMENT_NODAL rows at connected global nodes;
    // unwritten all-NaN rows do not contribute.
    [[nodiscard]] Field nodal_avg(const ModelData&   model_data,
                                  const std::string& target_name = {}) const;
    [[nodiscard]] Field nodal_sum(const ModelData&   model_data,
                                  const std::string& target_name = {}) const;

    // Returns the first three components of a row
    [[nodiscard]] Vec3 row_vec3(Index row) const;

    // Returns the first six components of a row
    [[nodiscard]] Vec6 row_vec6(Index row) const;

    // Applies scalar compound operations
    Field& operator+=(Precision scalar);
    Field& operator-=(Precision scalar);
    Field& operator*=(Precision scalar);
    Field& operator/=(Precision scalar);

    // Apply componentwise operations after matching domains and dimensions.
    // Names, physical units and coordinate bases remain caller responsibilities.
    Field& operator+=(const Field& other);
    Field& operator-=(const Field& other);
    Field& operator*=(const Field& other);
    Field& operator/=(const Field& other);

    // Componentwise field arithmetic
    [[nodiscard]] Field operator+(const Field& other) const;
    [[nodiscard]] Field operator-(const Field& other) const;
    [[nodiscard]] Field operator*(const Field& other) const;
    [[nodiscard]] Field operator/(const Field& other) const;

private:
    // shared layout and components per leaf
    FieldLayout::Ptr layout_     = std::make_shared<const FieldLayout>(0);
    Index            components_ = 0;

    // Validates domain and dimensions for an element-wise operation
    void validate_compatible(const Field& other, const char* operation) const;


    // Shared projection behind ip_extrapolate and ip_avg
    [[nodiscard]] Field ip_project(const ModelData&   model_data,
                                   const std::string& target_name,
                                   bool               average) const;

    // Shared gather behind nodal_avg and nodal_sum
    [[nodiscard]] Field nodal_gather(const ModelData&   model_data,
                                     const std::string& target_name,
                                     bool               average) const;
};

// Legacy field spelling; the alias does not impose a NODE domain.
using NodeData = Field;

} // namespace model
} // namespace fem
