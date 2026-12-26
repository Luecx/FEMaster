/**
 * @file field.cpp
 * @brief Implements dense field storage, arithmetic and domain-aware projection.
 *
 * The model-data implementation allocates row-major scalar vectors, converts
 * checked row/component indices into storage offsets and exposes non-owning data
 * access. Field arithmetic checks domain, layout and components when combining fields.
 * Compound operators modify their left operand, while binary operators return
 * independent results retaining the metadata of the left operand.
 *
 * Finite-value diagnostics and zero-divisor checks report numerical failures
 * through logging. Units, tensor component ordering, coordinate bases and dense
 * entity-row mapping remain responsibilities of model and result consumers.
 *
 * @see FieldMatrix
 * @see Field
 * @see FieldDomain
 *
 * @author Finn Eggers
 * @date 05.10.2026
 */

#include "field.h"

#include "../core/config.h"
#include "../core/logging.h"
#include "../core/parallel.h"
#include "../model/element/element.h"
#include "../model/model_data.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace fem {
namespace model {

// FieldMatrix storage and indexing

/**
 * @brief Allocates zero-initialized contiguous matrix storage.
 *
 * The matrix owns `rows * cols` Precision values in row-major order. Zero-sized
 * dimensions are allowed; size multiplication is not checked for overflow.
 *
 * @param rows Number of rows in the matrix.
 * @param cols Number of components stored per row.
 */
FieldMatrix::FieldMatrix(Index rows, Index cols)
    : rows_(rows),
      cols_(cols) {
    // Convert dimensions to the vector storage type before multiplication.
    const auto row_count = rows;
    const auto col_count = cols;

    data_.resize(row_count * col_count);
}

/**
 * @brief Returns the number of matrix rows.
 *
 * The returned dimension is stored independently of the scalar vector.
 *
 * @return The configured row count.
 */
Index FieldMatrix::rows() const {
    return rows_;
}

/**
 * @brief Returns the number of matrix columns.
 *
 * Columns represent consecutive scalar entries within each row.
 *
 * @return The configured column count.
 */
Index FieldMatrix::cols() const {
    return cols_;
}

/**
 * @brief Returns the number of allocated scalar values.
 *
 * This is the actual storage size, not a recomputed dimension product.
 *
 * @return The number of stored Precision values.
 */
Index FieldMatrix::size() const {
    return static_cast<Index>(data_.size());
}

/**
 * @brief Returns mutable access to a checked matrix entry.
 *
 * The row and column are mapped to contiguous row-major storage after bounds
 * validation in `offset()`.
 *
 * @param row Zero-based row index.
 * @param col Zero-based column index.
 * @return Reference to the selected scalar.
 */
Precision& FieldMatrix::operator()(Index row, Index col) {
    return data_[offset(row, col)];
}

/**
 * @brief Reads a checked matrix entry.
 *
 * Uses the same bounds-checked row-major mapping as mutable access.
 *
 * @param row Zero-based row index.
 * @param col Zero-based column index.
 * @return Copy of the selected scalar.
 */
Precision FieldMatrix::operator()(Index row, Index col) const {
    return data_[offset(row, col)];
}

/**
 * @brief Exposes the mutable contiguous row-major storage.
 *
 * The pointer is non-owning and may be invalidated by storage replacement.
 *
 * @return Pointer to the first scalar, or the empty vector data pointer.
 */
Precision* FieldMatrix::data() {
    return data_.data();
}

/**
 * @brief Exposes the read-only contiguous row-major storage.
 *
 * No copy is made; the pointer is valid only while the storage remains alive.
 *
 * @return Const pointer to the scalar data.
 */
const Precision* FieldMatrix::data() const {
    return data_.data();
}

/**
 * @brief Sets every stored scalar to zero.
 *
 * Dimensions and storage capacity remain unchanged.
 */
void FieldMatrix::set_zero() {
    std::fill(data_.begin(), data_.end(), Precision(0));
}

/**
 * @brief Sets every stored scalar to one.
 *
 * Dimensions and storage capacity remain unchanged.
 */
void FieldMatrix::set_ones() {
    std::fill(data_.begin(), data_.end(), Precision(1));
}

/**
 * @brief Marks all matrix entries as unavailable.
 *
 * Uses the quiet NaN representation of Precision without changing the shape.
 */
void FieldMatrix::fill_nan() {
    const Precision nan = std::numeric_limits<Precision>::quiet_NaN();

    std::fill(data_.begin(), data_.end(), nan);
}

/**
 * @brief Tests whether at least one stored scalar is finite.
 *
 * The scan stops at the first finite value. An empty matrix or one consisting
 * only of NaN and infinity returns false.
 *
 * @return True if any scalar satisfies `std::isfinite`.
 */
bool FieldMatrix::has_any_finite() const {
    // An early success avoids scanning the remaining storage.
    for (const Precision value : data_) {
        if (std::isfinite(static_cast<double>(value))) {
            return true;
        }
    }

    return false;
}

/**
 * @brief Checks indices and computes the row-major storage offset.
 *
 * The flat offset is `row * cols + col`. Both indices must be within the
 * configured matrix dimensions before storage is accessed.
 *
 * @param row Zero-based row index.
 * @param col Zero-based column index.
 * @return Position of the selected scalar in the contiguous vector.
 */
Index FieldMatrix::offset(Index row, Index col) const {
    // Reject invalid coordinates before computing the flattened index.
    logging::error(row >= 0 && row < rows_ && col >= 0 && col < cols_,
        "FieldMatrix: index (", row, ", ", col, ") is outside ", rows_, "x", cols_);

    return row * cols_ + col;
}

// Field metadata, access and arithmetic

/**
 * @brief Constructs a named, zero-initialized field with a flat layout.
 *
 * The field gets its own one-level layout with one entry per row. Values are
 * not converted between units or coordinate bases.
 *
 * @param field_name      Name used to identify the field.
 * @param field_domain    Domain associated with its rows.
 * @param row_count       Number of field rows.
 * @param component_count Number of scalar components per row.
 */
Field::Field(
    std::string field_name,
    FieldDomain field_domain,
    Index       row_count,
    Index       component_count)
    : Field(std::move(field_name),
            field_domain,
            std::make_shared<const FieldLayout>(row_count),
            component_count) {}

/**
 * @brief Constructs a named, zero-initialized field on a shared layout.
 *
 * The field owns one row per leaf of the layout. The layout itself is shared,
 * so all fields built from the same pointer describe the same structure.
 * Layouts without leaves give empty fields.
 *
 * @param field_name      Name used to identify the field.
 * @param field_domain    Domain associated with its rows.
 * @param field_layout    Shared index structure of the rows.
 * @param component_count Number of scalar components per row.
 */
Field::Field(
    std::string      field_name,
    FieldDomain      field_domain,
    FieldLayout::Ptr field_layout,
    Index            component_count)
    : name       (std::move(field_name)),
      domain     (field_domain),
      layout_    (std::move(field_layout)),
      components_(component_count) {
    // the layout defines the rows, the components must be positive
    logging::error(layout_ != nullptr,
        "Field '", name, "': layout must not be null");
    logging::error(components_ > 0,
        "Field '", name, "': components must be positive");

    values = FieldMatrix(layout_->leaves(), components_);
}

/**
 * @brief Returns the number of rows.
 *
 * Rows are the leaves of the layout.
 *
 * @return Index Number of rows.
 */
Index Field::rows() const {
    return layout_->leaves();
}

/**
 * @brief Returns the number of components per row.
 *
 * All rows of a field have the same number of components.
 *
 * @return Index Components per row.
 */
Index Field::components() const {
    return components_;
}

/**
 * @brief Returns the shared layout of the field.
 *
 * Fields created from the same layout share this pointer.
 *
 * @return const FieldLayout::Ptr& Layout describing the rows.
 */
const FieldLayout::Ptr& Field::layout() const {
    return layout_;
}

/**
 * @brief Creates an independent zero-filled field with the same layout.
 *
 * Shares the layout and copies domain and component count but uses the requested name.
 * The source field and its values are not modified.
 *
 * @param field_name Name assigned to the new field.
 * @return New field with zero-initialized storage.
 */
Field Field::zeros_like(std::string field_name) const {
    return Field(std::move(field_name), domain, layout_, components_);
}

/**
 * @brief Creates an independent NaN-filled field with the same layout.
 *
 * Preserves the source domain and dimensions. Nonfinite entries can be used
 * to mark values that are not provided for a result field.
 *
 * @param field_name Name assigned to the new field.
 * @return New field with all components set to quiet NaN.
 */
Field Field::nan_like(std::string field_name) const {
    // Reuse the matching layout before marking every component unavailable.
    Field result = zeros_like(std::move(field_name));
    result.fill_nan();
    return result;
}

/**
 * @brief Returns mutable access to a nodal or element field component.
 *
 * FieldMatrix performs the bounds check; this accessor does not reinterpret
 * the domain or component ordering.
 *
 * @param row Zero-based field row.
 * @param component Zero-based component.
 * @return Reference to the selected scalar.
 */
Precision& Field::operator()(Index row, Index component) {
    return values(row, component);
}

/**
 * @brief Reads one checked field component.
 *
 * The stored component is returned without unit or basis conversion.
 *
 * @param row Zero-based field row.
 * @param component Zero-based component.
 * @return Copy of the selected scalar.
 */
Precision Field::operator()(Index row, Index component) const {
    return values(row, component);
}

/**
 * @brief Returns mutable access to a scalar field row.
 *
 * This overload is only defined for fields with exactly one component.
 *
 * @param row Zero-based field row.
 * @return Reference to the row value.
 */
Precision& Field::operator()(Index row) {
    logging::error(components() == 1,
        "Field '", name, "': scalar access requires exactly one component");

    return values(row, 0);
}

/**
 * @brief Reads the value of a scalar field row.
 *
 * Rejects multi-component fields so the requested component is unambiguous.
 *
 * @param row Zero-based field row.
 * @return Copy of the row value.
 */
Precision Field::operator()(Index row) const {
    logging::error(components() == 1,
        "Field '", name, "': scalar access requires exactly one component");

    return values(row, 0);
}

/**
 * @brief Returns non-owning mutable access to the field storage.
 *
 * Entries are laid out row by row. The caller must preserve field lifetime.
 *
 * @return Pointer to the contiguous scalar data.
 */
Precision* Field::data() {
    return values.data();
}

/**
 * @brief Returns non-owning read-only access to the field storage.
 *
 * The returned pointer refers directly to the owned FieldMatrix values.
 *
 * @return Const pointer to the contiguous scalar data.
 */
const Precision* Field::data() const {
    return values.data();
}

/**
 * @brief Returns a writable view on the complete field.
 *
 * The view covers all entries of the outermost layout level and shares the
 * field storage. No values are copied.
 *
 * @return FieldView Writable view on all rows.
 */
FieldView Field::view() & {
    const std::span<Precision> storage(data(), static_cast<std::size_t>(values.size()));
    return {storage, domain, layout_.get(), 0, 0, layout_->level(0).size(), components_};
}

/**
 * @brief Returns a read-only view on the complete field.
 *
 * Read-only counterpart of the writable overload.
 *
 * @return ConstFieldView Read-only view on all rows.
 */
ConstFieldView Field::view() const & {
    const std::span<const Precision> storage(data(), static_cast<std::size_t>(values.size()));
    return {storage, domain, layout_.get(), 0, 0, layout_->level(0).size(), components_};
}

/**
 * @brief Returns a writable view on one entry of the outermost layout level.
 *
 * For element layouts the entry is the element's position in the layout, so the
 * view covers exactly the rows of that element, e.g. its IPs. Writes through
 * the view modify the field.
 *
 * @param entry Entry on the outermost level.
 * @return FieldView Writable view on the rows below the entry.
 */
FieldView Field::view(Index entry) & {
    return view()[entry];
}

/**
 * @brief Returns a read-only view on one entry of the outermost layout level.
 *
 * Read-only counterpart of the writable overload with identical selection.
 *
 * @param entry Entry on the outermost level.
 * @return ConstFieldView Read-only view on the rows below the entry.
 */
ConstFieldView Field::view(Index entry) const & {
    return view()[entry];
}

/**
 * @brief Sets all field values to zero.
 *
 * The field name, domain and dimensions are preserved.
 */
void Field::set_zero() {
    values.set_zero();
}

/**
 * @brief Sets all field values to one.
 *
 * The field name, domain and dimensions are preserved.
 */
void Field::set_ones() {
    values.set_ones();
}

/**
 * @brief Sets all field values to quiet NaN.
 *
 * The field name, domain and dimensions are preserved.
 */
void Field::fill_nan() {
    values.fill_nan();
}

/**
 * @brief Checks whether the field contains at least one finite value.
 *
 * Delegates to the owned FieldMatrix without requiring all entries to be finite.
 *
 * @return True if any stored component is finite.
 */
bool Field::has_any_finite() const {
    return values.has_any_finite();
}

/**
 * Reports whether an element-local result row was completely written.
 *
 * All-NaN rows are uncomputed and do not participate in recovery. Any mixture
 * of finite and missing values, or an infinity, indicates invalid recovery.
 *
 * @param row Zero-based element-local result row.
 * @return True when every component of the row is finite.
 */
bool Field::has_valid_row(Index row) const {
    logging::error(row >= 0 && row < rows(),
        "Field '", name, "': row ", row, " is outside the field");

    // Classify the complete row before reporting invalid numerical values
    bool any_finite   = false;
    bool any_nan      = false;
    bool any_infinite = false;

    for (Index component = 0; component < components(); ++component) {
        const Precision value = (*this)(row, component);
        any_finite   |= std::isfinite(value);
        any_nan      |= std::isnan(value);
        any_infinite |= std::isinf(value);
    }

    // A row must be completely written or completely uninitialized
    logging::error(!any_infinite,
        "Field '", name, "': infinite value in row ", row);
    logging::error(!(any_finite && any_nan),
        "Field '", name, "': partially written row ", row);

    return any_finite;
}

bool Field::is_nan_row(Index row) const {
    logging::error(row >= 0 && row < rows(),
        "Field '", name, "': row ", row, " is outside the field");
    const auto* begin = data() + row * components();
    return std::all_of(begin, begin + components(),
        [](Precision value) { return std::isnan(value); });
}

/**
 * @brief Tests a component for NaN or infinity.
 *
 * Despite its name, the method treats any nonfinite scalar as invalid.
 * Index validation is performed by the underlying matrix.
 *
 * @param row Zero-based field row.
 * @param component Zero-based component.
 * @return True if the selected value is not finite.
 */
bool Field::is_nan(Index row, Index component) const {
    const Precision value = values(row, component);

    return !std::isfinite(static_cast<double>(value));
}

/**
 * @brief Validates every field entry and reports its location on failure.
 *
 * The diagnostic includes the supplied label, row and component index.
 * Only values are checked; physical consistency and metadata/storage
 * invariants are outside the scope of this method.
 *
 * @param label Description of the quantity being validated.
 */
void Field::check_finite(const std::string& label) const {
    // Check each component so diagnostics identify its precise location.
    for (Index row = 0; row < rows(); ++row) {
        for (Index component = 0; component < components(); ++component) {
            logging::error(std::isfinite(static_cast<double>(values(row, component))),
                label, " row ", row, " has invalid value at component ", component);
        }
    }
}

/**
 * @brief Copies the leading three scalar components into a Vec3.
 *
 * At least three components are required. Additional components are ignored;
 * the stored component order and coordinate basis remain unchanged.
 *
 * @param row Zero-based field row.
 * @return Independent three-component vector.
 */
Vec3 Field::row_vec3(Index row) const {
    logging::error(components() >= 3,
        "Field '", name, "': row_vec3 requires at least three components");

    return Vec3(
        values(row, 0),
        values(row, 1),
        values(row, 2)
    );
}

/**
 * @brief Copies the leading six scalar components into a Vec6.
 *
 * At least six components are required. Additional components are ignored;
 * the stored component order and coordinate basis remain unchanged.
 *
 * @param row Zero-based field row.
 * @return Independent six-component vector.
 */
Vec6 Field::row_vec6(Index row) const {
    logging::error(components() >= 6,
        "Field '", name, "': row_vec6 requires at least six components");

    return Vec6(
        values(row, 0),
        values(row, 1),
        values(row, 2),
        values(row, 3),
        values(row, 4),
        values(row, 5)
    );
}

/**
 * @brief Adds a scalar to every component in place.
 *
 * Preserves field metadata and applies no finite-value validation.
 *
 * @param scalar Value added to each component.
 * @return Modified left operand.
 */
Field& Field::operator+=(Precision scalar) {
    Precision* field_data = values.data();

    for (Index i = 0; i < values.size(); ++i) {
        field_data[i] += scalar;
    }

    return *this;
}

/**
 * @brief Subtracts a scalar from every component in place.
 *
 * Preserves field metadata and applies no finite-value validation.
 *
 * @param scalar Value subtracted from each component.
 * @return Modified left operand.
 */
Field& Field::operator-=(Precision scalar) {
    Precision* field_data = values.data();

    for (Index i = 0; i < values.size(); ++i) {
        field_data[i] -= scalar;
    }

    return *this;
}

/**
 * @brief Multiplies every component by a scalar in place.
 *
 * This is a scalar-value operation, not a tensor product.
 *
 * @param scalar Uniform multiplier.
 * @return Modified left operand.
 */
Field& Field::operator*=(Precision scalar) {
    Precision* field_data = values.data();

    for (Index i = 0; i < values.size(); ++i) {
        field_data[i] *= scalar;
    }

    return *this;
}

/**
 * @brief Divides every component by a scalar in place.
 *
 * An exact zero divisor is rejected before any values are modified.
 * Nonfinite divisors and results are not otherwise checked.
 *
 * @param scalar Uniform divisor.
 * @return Modified left operand.
 */
Field& Field::operator/=(Precision scalar) {
    // Validate the uniform divisor before touching the destination.
    logging::error(scalar != Precision(0),
        "Field '", name, "': division by zero in scalar '/=' operation");

    Precision* field_data = values.data();

    for (Index i = 0; i < values.size(); ++i) {
        field_data[i] /= scalar;
    }

    return *this;
}

/**
 * @brief Adds a compatible field componentwise in place.
 *
 * Domain and dimensions must match; names, units and coordinate bases are
 * not compared. Self-use is supported through in-place arithmetic.
 *
 * @param other Field supplying the added components.
 * @return Modified left operand.
 */
Field& Field::operator+=(const Field& other) {
    // Confirm identical layouts before traversing the two scalar buffers.
    validate_compatible(other, "+=");

    Precision*       lhs = values.data();
    const Precision* rhs = other.values.data();

    for (Index i = 0; i < values.size(); ++i) {
        lhs[i] += rhs[i];
    }

    return *this;
}

/**
 * @brief Subtracts a compatible field componentwise in place.
 *
 * Domain and dimensions must match; names, units and coordinate bases are
 * not compared. Self-use is supported through in-place arithmetic.
 *
 * @param other Field supplying the subtracted components.
 * @return Modified left operand.
 */
Field& Field::operator-=(const Field& other) {
    // Confirm identical layouts before traversing the two scalar buffers.
    validate_compatible(other, "-=");

    Precision*       lhs = values.data();
    const Precision* rhs = other.values.data();

    for (Index i = 0; i < values.size(); ++i) {
        lhs[i] -= rhs[i];
    }

    return *this;
}

/**
 * @brief Multiplies compatible fields componentwise in place.
 *
 * This is an entrywise product, not matrix or tensor multiplication.
 * Domain and dimensions must match; physical meaning is caller-defined.
 *
 * @param other Field supplying the component multipliers.
 * @return Modified left operand.
 */
Field& Field::operator*=(const Field& other) {
    // Confirm identical layouts before traversing the two scalar buffers.
    validate_compatible(other, "*=");

    Precision*       lhs = values.data();
    const Precision* rhs = other.values.data();

    for (Index i = 0; i < values.size(); ++i) {
        lhs[i] *= rhs[i];
    }

    return *this;
}

/**
 * @brief Divides compatible fields componentwise in place.
 *
 * Domain and dimensions must match. Each denominator is checked for exact
 * zero immediately before division; a failure may leave earlier entries
 * modified. Units and component bases are not verified.
 *
 * @param other Field supplying the component divisors.
 * @return Modified left operand.
 */
Field& Field::operator/=(const Field& other) {
    // Validate layout once; denominators are checked during each update.
    validate_compatible(other, "/=");

    // Check each component so diagnostics identify its precise location.
    for (Index row = 0; row < rows(); ++row) {
        for (Index component = 0; component < components(); ++component) {
            // A zero in a later component leaves earlier divisions applied.
            const Precision denominator = other(row, component);
            logging::error(denominator != Precision(0),
                "Field '", name, "': division by zero at (", row, ",", component,
                ") in field '/=' with '", other.name, "'");

            values(row, component) /= denominator;
        }
    }

    return *this;
}

/**
 * @brief Returns the componentwise sum of two fields.
 *
 * Copies the left operand, then applies `+=`. The new field retains the left
 * operand's metadata, while both input fields remain unchanged.
 *
 * @param other Field added to this field.
 * @return Independent sum field.
 */
Field Field::operator+(const Field& other) const {
    // Compound arithmetic validates the inputs and preserves the left metadata.
    Field result = *this;
    result += other;
    return result;
}

/**
 * @brief Returns the componentwise difference of two fields.
 *
 * Copies the left operand, then applies `-=`. The new field retains the left
 * operand's metadata, while both input fields remain unchanged.
 *
 * @param other Field subtracted from this field.
 * @return Independent difference field.
 */
Field Field::operator-(const Field& other) const {
    // Compound arithmetic validates the inputs and preserves the left metadata.
    Field result = *this;
    result -= other;
    return result;
}

/**
 * @brief Returns the componentwise product of two fields.
 *
 * Copies the left operand, then applies `*=`. The operation is entrywise and
 * does not represent tensor or matrix multiplication.
 *
 * @param other Field multiplied with this field.
 * @return Independent product field.
 */
Field Field::operator*(const Field& other) const {
    // Compound arithmetic validates the inputs and preserves the left metadata.
    Field result = *this;
    result *= other;
    return result;
}

/**
 * @brief Returns the componentwise quotient of two fields.
 *
 * Copies the left operand, then applies `/=`. Denominator checks are inherited
 * from the compound operator; the input fields are not modified.
 *
 * @param other Field dividing this field.
 * @return Independent quotient field.
 */
Field Field::operator/(const Field& other) const {
    // Compound arithmetic validates the inputs and preserves the left metadata.
    Field result = *this;
    result /= other;
    return result;
}

/**
 * @brief Validates layouts before componentwise field operations.
 *
 * Requires identical domains, layouts and component counts. Layouts are
 * compared structurally, so fields with separately built but equal layouts are
 * compatible. Names, units, coordinate bases and physical component meanings
 * are not compared.
 *
 * @param other Field whose metadata is compared.
 * @param operation Operator name used in an error message.
 */
void Field::validate_compatible(const Field& other,
                                const char*  operation) const {
    // Compare the entity domain separately from the rectangular field shape.
    logging::error(domain == other.domain,
        "Field '", name, "': domain mismatch in '", operation, "' (",
        static_cast<Index>(domain), " vs ", static_cast<Index>(other.domain), ")"
    );

    logging::error(*layout_ == *other.layout_,
        "Field '", name, "': layout mismatch in '", operation, "' with '", other.name, "'");
    logging::error(components() == other.components(),
        "Field '", name, "': component mismatch in '", operation, "' (",
        components(), " vs ", other.components(), ")");
}

/**
 * @brief Extrapolates integration-point values to the element nodes.
 *
 * Every element supplies a reference-space operator `E` that maps its IP
 * values to its nodes,
 *
 *     S_nodal = E * S_ip,
 *
 * with `E` of size `n_nodes x num_ip`. Elements without an operator or without
 * a complete source block leave their output rows undefined (NaN).
 *
 * @param model_data Compiled elements and the shared element field layouts.
 * @param target_name Optional output field name, defaults to the source name.
 * @return ELEMENT_NODAL field with the same number of components.
 */
Field Field::ip_extrapolate(const ModelData& model_data, const std::string& target_name) const {
    return ip_project(model_data, target_name, false);
}

/**
 * @brief Averages integration-point values over each element.
 *
 * Every element supplies relative quadrature weights `w` of its IPs,
 *
 *     S_avg = (w^T S_ip) / sum_i w_i.
 *
 * The average is defined on the reference element: no Jacobian or physical
 * volume weighting is applied. Elements without weights or without a complete
 * source block leave their output row undefined (NaN).
 *
 * @param model_data Compiled elements and the shared element field layouts.
 * @param target_name Optional output field name, defaults to the source name.
 * @return ELEMENT field with the same number of components.
 */
Field Field::ip_avg(const ModelData& model_data, const std::string& target_name) const {
    return ip_project(model_data, target_name, true);
}

/**
 * @brief Projects integration-point blocks with element-supplied operators.
 *
 * Each element reads the view of its entry in the ELEMENT_IP layout and writes either its element-nodal rows (extrapolation)
 * or its single element row (averaging). The row ranges of different elements
 * are disjoint, so the elements are processed in parallel without locking.
 * Blocks containing an unwritten row are skipped as a whole.
 *
 * @param model_data Compiled elements and the shared element field layouts.
 * @param target_name Optional output field name, defaults to the source name.
 * @param average Average with integration weights; otherwise extrapolate.
 * @return ELEMENT field when averaging, ELEMENT_NODAL field otherwise.
 */
Field Field::ip_project(const ModelData&   model_data,
                        const std::string& target_name,
                        bool               average) const {
    // Validate the source layout against the compiled IP enumeration
    logging::error(domain == FieldDomain::ELEMENT_IP,
        "Field '", name, "': IP projection requires ELEMENT_IP input");
    logging::error(*layout_ == *model_data.layout(FieldDomain::ELEMENT_IP),
        "Field '", name, "': layout does not match the element IP layout");

    // Undefined rows stay NaN for elements without operator or complete source
    const FieldDomain target_domain = average ? FieldDomain::ELEMENT : FieldDomain::ELEMENT_NODAL;
    const std::string result_name   = target_name.empty() ? name : target_name;
    Field             output        = model_data.create_field_(result_name, target_domain, components());

    parallel::for_index(static_cast<Index>(model_data.elements.size()), global_config.max_threads,
        [&](Index elem_idx, Index /*worker*/) {
            const auto& element = model_data.elements[elem_idx];
            if (!element || element->num_ip() == 0) return;

            const Index ip_count  = element->num_ip();
            const Index first_row = layout_->leaf_begin(elem_idx);

            // Query the element operator; an empty operator means unsupported
            const RowMatrix* E          = nullptr;
            DynamicVector    weights;
            Precision        weight_sum = Precision(0);

            if (average) {
                weights = element->integration_weights();
                if (weights.size() == 0) return;
                weight_sum = weights.sum();

                logging::error(weights.size() == ip_count,
                    "Field '", name, "': element ", element->label(), " returns ", weights.size(),
                    " integration weights for ", ip_count, " IPs");
                logging::error(weights.allFinite() && std::isfinite(weight_sum) && weight_sum != Precision(0),
                    "Field '", name, "': element ", element->label(), " returns invalid integration weights");
            } else {
                E = &element->extrapolation_matrix();
                if (E->size() == 0) return;

                logging::error(E->rows() == element->n_nodes(),
                    "Field '", name, "': extrapolation matrix of element ", element->label(),
                    " has ", E->rows(), " rows for ", element->n_nodes(), " nodes");
                logging::error(E->cols() == ip_count,
                    "Field '", name, "': extrapolation matrix of element ", element->label(),
                    " has ", E->cols(), " columns for ", ip_count, " IPs");
            }

            // Skip blocks with unwritten rows instead of propagating partial values
            for (Index ip = 0; ip < ip_count; ++ip) {
                if (!has_valid_row(first_row + ip)) return;
            }

            // Map the local source and target blocks without copying
            const auto source = view(elem_idx);
            const auto target = average
                ? output.view(elem_idx)
                : output.view(element->field_entry);

            Eigen::Map<const RowMatrix> values(source.data(), source.leaves(), source.components());
            Eigen::Map<RowMatrix>       result(target.data(), target.leaves(), target.components());

            // S_avg = w^T S_ip / sum(w)  or  S_nodal = E S_ip
            if (average) {
                result = (weights.transpose() * values) / weight_sum;
            } else {
                result.noalias() = *E * values;
            }
        }, Index(8));

    return output;
}

/**
 * Projects element-local nodal values onto global nodes by equal averaging.
 *
 * Nodes with no valid contributing element remain NaN, distinguishing missing
 * results from zero.
 *
 * @param model_data Compiled element connectivity and element field layouts.
 * @param target_name Optional output field name, defaults to the source name.
 * @return Global nodal field with the same number of components.
 */
Field Field::nodal_avg(const ModelData& model_data, const std::string& target_name) const {
    return nodal_gather(model_data, target_name, true);
}

/**
 * Accumulates element-local nodal values at global nodes.
 *
 * Used for element-nodal force contributions such as internal forces. Nodes
 * with no valid contributing element are zero.
 *
 * @param model_data Compiled element connectivity and element field layouts.
 * @param target_name Optional output field name, defaults to the source name.
 * @return Global nodal field with the same number of components.
 */
Field Field::nodal_sum(const ModelData& model_data, const std::string& target_name) const {
    return nodal_gather(model_data, target_name, false);
}

/**
 * Gathers element-local nodal rows at their global nodes.
 *
 * Dense elements and auxiliary point elements are both visited through their
 * entry in the ELEMENT_NODAL layout. Uncomputed element-local rows remain all NaN and are
 * omitted. Fully finite rows participate, including values equal to zero. The
 * compact node gather permits independent parallel reduction per global node.
 *
 * @param model_data Compiled element connectivity and element field layouts.
 * @param target_name Optional output field name, defaults to the source name.
 * @param average Divide by the number of contributions; otherwise sum.
 * @return Global nodal field with the same number of components.
 */
Field Field::nodal_gather(const ModelData&   model_data,
                          const std::string& target_name,
                          bool               average) const {
    // Validate source domain and the compiled model topology
    logging::error(domain == FieldDomain::ELEMENT_NODAL,
        "Field '", name, "': nodal projection requires ELEMENT_NODAL input");
    logging::error(model_data.state.positions != nullptr,
        "Field '", name, "': model positions are not initialized");
    logging::error(*layout_ == *model_data.layout(FieldDomain::ELEMENT_NODAL),
        "Field '", name, "': layout does not match the element-nodal layout");

    const Index       node_count  = model_data.state.positions->rows();
    const std::string result_name = target_name.empty() ? name : target_name;

    // Visits every valid element-local row of dense and point elements once
    auto for_each_row = [&](auto&& visit) {
        for (const auto* list : {&model_data.elements, &model_data.point_elements}) {
            for (const auto& element : *list) {
                if (!element) continue;

                const Index offset = layout_->leaf_begin(element->field_entry);
                for (Index local = 0; local < element->n_nodes(); ++local) {
                    if (!has_valid_row(offset + local)) continue;

                    const Index node = element->nodes()[local];
                    logging::error(node >= 0 && node < node_count,
                        "Field '", name, "': invalid node ID ", node);
                    visit(node, offset + local);
                }
            }
        }
    };

    // Count contributions and convert them to contiguous per-node gather ranges
    std::vector<Index> node_offsets(node_count + 1, Index(0));
    for_each_row([&](Index node, Index /*row*/) {
        ++node_offsets[node + 1];
    });

    for (Index node = 0; node < node_count; ++node) {
        node_offsets[node + 1] += node_offsets[node];
    }

    std::vector<Index> source_rows  (node_offsets.back());
    std::vector<Index> write_offsets = node_offsets;

    for_each_row([&](Index node, Index row) {
        source_rows[write_offsets[node]++] = row;
    });

    // Independent global-node reductions; no atomics or worker-local fields.
    // Averages leave uncovered nodes NaN, sums leave them zero.
    Field nodal = model_data.create_field_(result_name, FieldDomain::NODE, components(), average);

    parallel::for_index(node_count, global_config.max_threads,
        [&](Index node, Index /*worker*/) {
            const Index begin = node_offsets[node];
            const Index end   = node_offsets[node + 1];
            if (begin == end) return;

            for (Index component = 0; component < components(); ++component) {
                nodal(node, component) = Precision(0);
            }

            for (Index entry = begin; entry < end; ++entry) {
                const Index source = source_rows[entry];
                for (Index component = 0; component < components(); ++component) {
                    nodal(node, component) += (*this)(source, component);
                }
            }

            if (!average) return;

            const Precision count = static_cast<Precision>(end - begin);
            for (Index component = 0; component < components(); ++component) {
                nodal(node, component) /= count;
            }
        }, Index(256));

    return nodal;
}

} // namespace model
} // namespace fem

