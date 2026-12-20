#pragma once
#include "../sparse/make_sparse_plan.h"
#include <array>
#include <bit>
#include <iomanip>
#include <limits>
#include <map>
#include <memory>
#include <ostream>
#include <string>
#include <tuple>
#include <vector>
#include "scalar_program.h"

namespace fem::tensor_expression::detail {

/**
 * @brief Lowering of an optimized tensor plan into a scalar SSA graph.
 *
 * Products and additions are flattened into separate scalar nodes and the
 * scalar graph applies global primitive CSE. No algebraic expansion or
 * reassociation of the existing summation order is needed.
 *
 * Nodes are lowered in plan order. Each operation decides how it is lowered
 * (lower hook): ordinary nodes emit the recipes of the sparse plan,
 * primitives emit their function, and a dense matrix product may be kept as
 * one matrix kernel. This class provides the services for these hooks.
 *
 * @tparam Sparse  Sparse plan type (static or dynamic storage).
 */
template<class Sparse>
class ScalarLowering {
public:
    using MatrixProduct = ScalarGraph::MatrixProduct;

private:
    const Plan&   plan_;
    const Sparse& sparse_;
    bool          hybrid_;

    // Result and scalar node of every sparse value slot
    ScalarProgram      result_;
    std::vector<Index> slots_;

public:
    ScalarLowering(const Plan& plan, const Sparse& sparse, bool hybrid)
        : plan_(plan)
        , sparse_(sparse)
        , hybrid_(hybrid)
        , slots_(sparse.slot_count, invalid_node) {}

    // ---------------------------------------------------------------------
    // Interface for the lower hooks of the operations (graph/ops)
    // ---------------------------------------------------------------------

    // Tensor plan, sparse plan and mode
    const Plan&   plan()   const { return plan_; }
    const Sparse& sparse() const { return sparse_; }
    bool          hybrid() const { return hybrid_; }

    // Scalar graph that receives the nodes
    ScalarGraph& graph() { return result_.graph; }

    // Scalar node of a sparse value slot (must already be defined)
    Index slot(Index n) const {
        if (slots_.at(n) == invalid_node) throw std::logic_error("undefined scalar slot");
        return slots_[n];
    }

    // Define the scalar node of a sparse value slot
    void assign(Index n, Index value) { slots_.at(n) = value; }

    // Scalar node of coefficient i of a tensor node (constant or slot)
    Index component(NodeId id, Index i) {
        const auto c = sparse_.components[plan_.offset[id] + i];
        return c.fixed() ? result_.graph.constant(c.constant) : slot(c.slot);
    }

    // Scalar node of term i of the sparse plan: scale * a (* b)
    Index term(Index i) {
        const auto t     = sparse_.terms[i];
        Index      value = slot(t.a);
        if (t.b != invalid_node) value = result_.graph.mul(value, slot(t.b));
        return result_.graph.scale(value, t.scale);
    }

    // Emit all recipes of a node: constant + sum of terms, in plan order
    void recipes(NodeId id) {
        const auto layout = sparse_.layouts[id];
        for (Index j = 0; j < layout.recipe_count; ++j) {
            const auto r   = sparse_.recipes[layout.first_recipe + j];
            auto       sum = term(r.first_term);
            if (r.constant != 0.) sum = result_.graph.add(result_.graph.constant(r.constant), sum);
            for (Index k = 1; k < r.term_count; ++k) sum = result_.graph.add(sum, term(r.first_term + k));
            slots_[r.destination] = sum;
        }
    }

    // Emit a nonlinear primitive into its dedicated slots, if it is demanded
    template<class Op>
    void primitive(NodeId id, const Op& op) {
        const auto layout = sparse_.layouts[id];
        if (layout.special_offset == invalid_node) return;

        // Operand and result sizes (at most 3 x 3)
        const auto  source   = plan_.graph.child(id, 0);
        const Index in_size  = plan_.graph.nodes[source].shape.size();
        const Index out_size = plan_.graph.nodes[id].shape.size();
        if (in_size > 9 || out_size > 9) throw std::logic_error("primitive operand too large");

        // Scalar nodes of the operand coefficients
        std::array<Index, 9> in{};
        std::array<Index, 9> out{};
        for (Index j = 0; j < in_size; ++j) in[j] = component(source, j);

        // Function of the operation
        op.lower_scalar(result_.graph, in.data(), out.data());
        for (Index j = 0; j < out_size; ++j) slots_[layout.special_offset + j] = out[j];
    }

    // ---------------------------------------------------------------------
    // Lowering
    // ---------------------------------------------------------------------

    // Lower all nodes and collect the dense outputs
    ScalarProgram run() {
        auto& graph = result_.graph;

        // Inputs: every bound coefficient is an input node
        result_.inputs = plan_.graph.input_count;
        for (Index i = 0; i < result_.inputs; ++i) {
            const auto id = plan_.graph.inputs[i];
            for (Index j = 0; j < plan_.graph.nodes[id].shape.size(); ++j) {
                const auto c = sparse_.components[plan_.offset[id] + j];
                slots_.at(c.slot) = graph.make(ScalarGraph::Op::input, i, j);
            }
        }

        // Every node in topological order, lowered by its operation
        for (Index i = 0; i < plan_.count; ++i) {
            const auto id = plan_.order[i];
            plan_.graph.nodes[id].visit([&](const auto& op) { op.lower(*this, id); });
        }

        // Dense outputs, including constant coefficients
        for (Index i = 0; i < plan_.output_count; ++i) {
            const auto id  = plan_.outputs[i];
            auto&      dst = result_.outputs.emplace_back();
            for (Index j = 0; j < plan_.graph.nodes[id].shape.size(); ++j) dst.push_back(component(id, j));
        }
        return std::move(result_);
    }
};

// Large graphs need not consume a C++ constexpr evaluation budget. This is
// used only by the offline generator, never by the numerical kernel.
template<class Definition>
ScalarProgram lower_scalar_offline(bool hybrid=false) {
    auto plan=make_plan_offline<Definition>();
    auto builder=std::make_unique<SparseBuilder<0,0,64,0>>(*plan);
    auto sparse=builder->build_and_prune();
    return ScalarLowering<decltype(sparse)>(*plan,sparse,hybrid).run();
}

} // namespace fem::tensor_expression::detail
