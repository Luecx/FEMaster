#pragma once
#include "../graph/sparse/make_sparse_plan.h"
#include "../core/tensor.h"
#include <algorithm>
#include <stdexcept>
#include <type_traits>

// Keep the numerical kernel visible to the optimizer, even for large graphs.
#if defined(__GNUC__) || defined(__clang__)
#define FEM_TENSOR_EXPRESSION_INLINE [[gnu::always_inline]] inline
#else
#define FEM_TENSOR_EXPRESSION_INLINE inline
#endif

namespace fem::tensor_expression {

template<class Definition>
class Kernel {
    static constexpr auto plan=detail::make_plan<Definition>();
    static constexpr auto sparse=detail::make_sparse_plan<Definition>();

    // Only demanded, distinct, nonconstant tensor coefficients occupy memory.
    std::array<double,sparse.slot_count> storage_{};
    std::array<bool,plan.graph.input_count> bound_{};
    bool valid_=false;

    template<detail::Component C>
    double load() const {
        if constexpr (C.fixed()) return C.constant;
        else return storage_[C.slot];
    }

    template<NodeId Id,Index I>
    double component() const {
        return load<sparse.components[plan.offset[Id]+I]>();
    }

    template<Index T>
    double term() const {
        constexpr auto t=sparse.terms[T];
        double result=storage_[t.a];
        if constexpr (t.b!=invalid_node) result*=storage_[t.b];
        if constexpr (t.scale==1.) return result;
        else if constexpr (t.scale==-1.) return -result;
        else return t.scale*result;
    }

    // Each remaining scalar assignment is expanded exactly once. The
    // template parameters are flat recipe/term indices, never expression trees.
    template<Index R,Index... I>
    FEM_TENSOR_EXPRESSION_INLINE void evaluate_recipe(std::index_sequence<I...>) {
        constexpr auto r=sparse.recipes[R];
        static_assert(r.term_count>0);
        double sum=term<r.first_term>();
        if constexpr (r.constant!=0.) sum=r.constant+sum;
        ((sum+=term<r.first_term+1+I>()),...);
        storage_[r.destination]=sum;
    }

    template<NodeId Id,Index Offset=0,Index... I>
    FEM_TENSOR_EXPRESSION_INLINE void evaluate_recipes(std::index_sequence<I...>) {
        constexpr Index first=sparse.layouts[Id].first_recipe+Offset;
        (evaluate_recipe<first+I>(std::make_index_sequence<sparse.recipes[first+I].term_count-1>{}),...);
    }

    template<NodeId Id,Index... I>
    auto gather(std::index_sequence<I...>) const {
        return std::array<double,sizeof...(I)>{component<Id,I>()...};
    }

    template<NodeId Id,Index... Blocks>
    FEM_TENSOR_EXPRESSION_INLINE void evaluate_recipe_blocks(std::index_sequence<Blocks...>) {
        constexpr Index count=sparse.layouts[Id].recipe_count;
        constexpr Index width=128;
        (evaluate_recipes<Id,Blocks*width>(std::make_index_sequence<
            std::min(width,count-Blocks*width)>{}),...);
    }

    // Nonlinear primitive (sin, inverse, ...) into its dedicated slots. The
    // concrete operation is recovered from the variant at compile time, so
    // its evaluate() is called directly, without any runtime dispatch
    template<NodeId Id>
    FEM_TENSOR_EXPRESSION_INLINE void evaluate_special() {
        constexpr const auto& n=plan.graph.nodes[Id];
        using Op=std::variant_alternative_t<n.op.index(),OperationVariant>;
        constexpr Op op=std::get<n.op.index()>(n.op);

        // Operand coefficients (constants or slots)
        constexpr auto input=plan.graph.child(Id,0);
        const auto in=gather<input>(std::make_index_sequence<plan.graph.nodes[input].shape.size()>{});

        // Result into the dedicated slots of the node
        op.evaluate(in.data(),storage_.data()+sparse.layouts[Id].special_offset);
    }

    template<NodeId Id>
    FEM_TENSOR_EXPRESSION_INLINE void evaluate_node() {
        constexpr auto l=sparse.layouts[Id];
        if constexpr (l.special_offset!=invalid_node) evaluate_special<Id>();
        // Limit large folds while preserving the original GCC path for
        // smaller kernels. Clang has a default expression depth of 256.
#if defined(__clang__)
        constexpr Index fold_limit=128;
#else
        constexpr Index fold_limit=512;
#endif
        if constexpr (l.recipe_count>fold_limit)
            evaluate_recipe_blocks<Id>(std::make_index_sequence<(l.recipe_count+127)/128>{});
        else if constexpr (l.recipe_count>0)
            evaluate_recipes<Id>(std::make_index_sequence<l.recipe_count>{});
    }

    // Nodes are expanded in blocks: a single fold over thousands of nodes
    // exceeds the expression nesting limits of the compilers
    static constexpr Index node_block_size=128;

    template<Index First,Index... I>
    FEM_TENSOR_EXPRESSION_INLINE void evaluate_nodes(std::index_sequence<I...>) {
        (evaluate_node<plan.order[First+I]>(),...);
    }

    template<Index... Blocks>
    FEM_TENSOR_EXPRESSION_INLINE void evaluate_all(std::index_sequence<Blocks...>) {
        (evaluate_nodes<Blocks*node_block_size>(std::make_index_sequence<
            std::min(node_block_size,plan.count-Blocks*node_block_size)>{}),...);
    }

    // Dense outputs use static source and destination indices, including
    // structural constants. Small blocks limit the size of fold expressions.
    static constexpr Index output_block_size=64;

    template<bool Add,NodeId Id,Index First,Index... I>
    FEM_TENSOR_EXPRESSION_INLINE void write_output_block(double* destination,std::index_sequence<I...>) const {
        if constexpr (Add) ((destination[First+I]+=component<Id,First+I>()),...);
        else ((destination[First+I]=component<Id,First+I>()),...);
    }

    template<bool Add,NodeId Id,Index Block>
    FEM_TENSOR_EXPRESSION_INLINE void write_output_block(double* destination) const {
        constexpr Index first=Block*output_block_size;
        constexpr Index size=plan.graph.nodes[Id].shape.size();
        constexpr Index count=std::min(output_block_size,size-first);
        write_output_block<Add,Id,first>(destination,std::make_index_sequence<count>{});
    }

    template<bool Add,NodeId Id,Index... Block>
    FEM_TENSOR_EXPRESSION_INLINE void write_output(double* destination,std::index_sequence<Block...>) const {
        (write_output_block<Add,Id,Block>(destination),...);
    }

    // Write (or add) output I into a flat row-major array of its full size
    template<bool Add,Index I>
    FEM_TENSOR_EXPRESSION_INLINE void output_into(double* destination) const {
        static_assert(I<plan.output_count);
        constexpr auto id=plan.outputs[I];
        constexpr Index size=plan.graph.nodes[id].shape.size();
        if (!valid_) throw std::logic_error("evaluate first");
        constexpr Index blocks=(size+output_block_size-1)/output_block_size;
        write_output<Add,id>(destination,std::make_index_sequence<blocks>{});
    }

    // Size of output I
    template<Index I>
    static constexpr Index output_size=plan.graph.nodes[plan.outputs[I]].shape.size();

public:
    static constexpr Index inputs=plan.graph.input_count;
    static constexpr Index outputs=plan.output_count;
    static constexpr Index graph_nodes=plan.count;
    static constexpr Index graph_raw_nodes=plan.graph.node_count;
    static constexpr Index storage_bytes=sparse.slot_count*sizeof(double);
    static constexpr Index dense_storage_bytes=plan.storage_size*sizeof(double);
    static constexpr Index stored_components=sparse.slot_count;
    static constexpr Index numerical_recipes=sparse.recipe_count;
    static constexpr Index contraction_terms=sparse.term_count;

    // Bind input I from a flat row-major array of its full size
    template<Index I>
    void bind(const double* x) {
        static_assert(I<plan.graph.input_count);
        constexpr auto id=plan.graph.inputs[I];
        constexpr auto offset=sparse.components[plan.offset[id]].slot;
        std::copy_n(x,plan.graph.nodes[id].shape.size(),storage_.data()+offset);
        bound_[I]=true;valid_=false;
    }

    // Bind input I from a tensor of matching shape
    template<Index I,class S>
    void bind(const Tensor<S>& x) {
        static_assert(I<plan.graph.input_count);
        static_assert(dimensions<S>()==plan.graph.nodes[plan.graph.inputs[I]].shape);
        bind<I>(x.values.data());
    }

    FEM_TENSOR_EXPRESSION_INLINE void evaluate() {
        for (bool b:bound_) if (!b) throw std::logic_error("unbound tensor input");
        evaluate_all(std::make_index_sequence<(plan.count+node_block_size-1)/node_block_size>{});
        valid_=true;
    }

    // Outputs are always independent, dense tensors. Nothing in the public API
    // depends on the compact internal representation.
    template<Index I>
    void get_into(double* destination) const { output_into<false,I>(destination); }

    template<Index I,Index N>
    void get_into(std::array<double,N>& destination) const {
        static_assert(N==output_size<I>);
        output_into<false,I>(destination.data());
    }

    // Assemble an integration-point contribution without a temporary tensor.
    template<Index I>
    FEM_TENSOR_EXPRESSION_INLINE void add_into(double* destination) const { output_into<true,I>(destination); }

    template<Index I,Index N>
    FEM_TENSOR_EXPRESSION_INLINE void add_into(std::array<double,N>& destination) const {
        static_assert(N==output_size<I>);
        output_into<true,I>(destination.data());
    }

    template<Index I>
    auto get() const {
        static_assert(I<plan.output_count);
        constexpr auto id=plan.outputs[I];
        using S=ShapeOf<plan.graph.nodes[id].shape>;
        Tensor<S> result;
        get_into<I>(result.values);
        return result;
    }
};

} // namespace fem::tensor_expression

#undef FEM_TENSOR_EXPRESSION_INLINE
