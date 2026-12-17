#pragma once
#include "sparsity.h"
#include "../core/tensor.h"
#include <algorithm>
#include <stdexcept>
#include <type_traits>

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
    void evaluate_recipe(std::index_sequence<I...>) {
        constexpr auto r=sparse.recipes[R];
        static_assert(r.term_count>0);
        double sum=term<r.first_term>();
        if constexpr (r.constant!=0.) sum=r.constant+sum;
        ((sum+=term<r.first_term+1+I>()),...);
        storage_[r.destination]=sum;
    }

    template<NodeId Id,Index... I>
#if defined(__GNUC__) || defined(__clang__)
    [[gnu::always_inline]]
#endif
    inline void evaluate_recipes(std::index_sequence<I...>) {
        constexpr Index first=sparse.layouts[Id].first_recipe;
        (evaluate_recipe<first+I>(std::make_index_sequence<sparse.recipes[first+I].term_count-1>{}),...);
    }

    template<NodeId Id,Index... I>
    auto gather(std::index_sequence<I...>) const {
        return std::array<double,sizeof...(I)>{component<Id,I>()...};
    }

    template<NodeId Id>
#if defined(__GNUC__) || defined(__clang__)
    [[gnu::always_inline]]
#endif
    inline void evaluate_special() {
        constexpr auto n=plan.graph.nodes[Id];
        constexpr auto input=plan.graph.child(Id,0);
        constexpr auto offset=sparse.layouts[Id].special_offset;
        double* out=storage_.data()+offset;
        if constexpr (n.op==Operation::inverse || n.op==Operation::determinant) {
            const auto a=gather<input>(std::make_index_sequence<9>{});
            const auto c=detail::cofactors(a.data());
            const double det=detail::determinant3(a.data(),c);
            if constexpr (n.op==Operation::determinant) out[0]=det;
            else {
                const double inv_det=1./det;
                [&]<Index... I>(std::index_sequence<I...>) {
                    ((out[I]=c[(I%3)*3+I/3]*inv_det),...);
                }(std::make_index_sequence<9>{});
            }
        } else {
            const double a=component<input,0>();
            if constexpr (n.op==Operation::reciprocal) out[0]=1./a;
            else if constexpr (n.op==Operation::sin) out[0]=std::sin(a);
            else if constexpr (n.op==Operation::cos) out[0]=std::cos(a);
            else if constexpr (n.op==Operation::exp) out[0]=std::exp(a);
            else if constexpr (n.op==Operation::sqrt) out[0]=std::sqrt(a);
            else if constexpr (n.op==Operation::sinc2 || n.op==Operation::cosc2)
                out[0]=rodrigues_coefficient<n.op==Operation::sinc2,n.p>(a);
        }
    }

    template<NodeId Id>
#if defined(__GNUC__) || defined(__clang__)
    [[gnu::always_inline]]
#endif
    inline void evaluate_node() {
        constexpr auto l=sparse.layouts[Id];
        if constexpr (l.special_offset!=invalid_node) evaluate_special<Id>();
        if constexpr (l.recipe_count>0)
            evaluate_recipes<Id>(std::make_index_sequence<l.recipe_count>{});
    }

    template<Index... I>
    void evaluate_all(std::index_sequence<I...>) {
        (evaluate_node<plan.order[I]>(),...);
    }

    // Dense outputs use static source and destination indices, including
    // structural constants. Small blocks limit the size of fold expressions.
    static constexpr Index output_block_size=64;

    template<NodeId Id,Index First,Index... I>
    void write_output_block(double* destination,std::index_sequence<I...>) const {
        ((destination[First+I]=component<Id,First+I>()),...);
    }

    template<NodeId Id,Index Block>
    void write_output_block(double* destination) const {
        constexpr Index first=Block*output_block_size;
        constexpr Index size=plan.graph.nodes[Id].shape.size();
        constexpr Index count=std::min(output_block_size,size-first);
        write_output_block<Id,first>(destination,std::make_index_sequence<count>{});
    }

    template<NodeId Id,Index... Block>
    void write_output(double* destination,std::index_sequence<Block...>) const {
        (write_output_block<Id,Block>(destination),...);
    }

public:
    static constexpr Index graph_nodes=plan.count;
    static constexpr Index graph_raw_nodes=plan.graph.node_count;
    static constexpr Index storage_bytes=sparse.slot_count*sizeof(double);
    static constexpr Index dense_storage_bytes=plan.storage_size*sizeof(double);
    static constexpr Index stored_components=sparse.slot_count;
    static constexpr Index numerical_recipes=sparse.recipe_count;
    static constexpr Index contraction_terms=sparse.term_count;

    template<Index I,class S>
    void bind(const Tensor<S>& x) {
        static_assert(I<plan.graph.input_count);
        constexpr auto id=plan.graph.inputs[I];
        static_assert(dimensions<S>()==plan.graph.nodes[id].shape);
        constexpr auto offset=sparse.components[plan.offset[id]].slot;
        std::copy_n(x.values.data(),S::size,storage_.data()+offset);
        bound_[I]=true;valid_=false;
    }

    void evaluate() {
        for (bool b:bound_) if (!b) throw std::logic_error("unbound tensor input");
        evaluate_all(std::make_index_sequence<plan.count>{});
        valid_=true;
    }

    // Outputs are always independent, dense tensors. Nothing in the public API
    // depends on the compact internal representation.
    template<Index I,Index N>
    void get_into(std::array<double,N>& destination) const {
        static_assert(I<plan.output_count);
        constexpr auto id=plan.outputs[I];
        static_assert(N==plan.graph.nodes[id].shape.size());
        if (!valid_) throw std::logic_error("evaluate first");
        constexpr Index blocks=(N+output_block_size-1)/output_block_size;
        write_output<id>(destination.data(),std::make_index_sequence<blocks>{});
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

template<class Definition>
auto compile(Definition) {
    static_assert(std::is_empty_v<Definition>,"compile expects a stateless graph definition");
    return Kernel<Definition>{};
}

} // namespace fem::tensor_expression
