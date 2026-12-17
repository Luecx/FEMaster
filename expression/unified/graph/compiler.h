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

    template<Index R,Index... I>
    void evaluate_recipe(std::index_sequence<I...>) {
        constexpr auto r=sparse.recipes[R];
        storage_[r.destination]=(r.constant+...+term<r.first_term+I>());
    }

    template<NodeId Id,Index... I>
    void evaluate_recipes(std::index_sequence<I...>) {
        constexpr Index first=sparse.layouts[Id].first_recipe;
        (evaluate_recipe<first+I>(std::make_index_sequence<sparse.recipes[first+I].term_count>{}),...);
    }

    // Large, irregular tensors use compact contraction tables instead of
    // generating a separate C++ instantiation for every coefficient.
    template<NodeId Id>
    void evaluate_large() {
        constexpr auto l=sparse.layouts[Id];
        constexpr auto first_recipe=sparse.recipes[l.first_recipe];
        constexpr auto first_term=sparse.terms[first_recipe.first_term];
        // Common case in derivative contractions: each distinct result is
        // a single product (or scaling). Keep the loop free of inner dispatch.
        constexpr bool uniform=[] {
            constexpr auto layout=sparse.layouts[Id];
            constexpr auto first=sparse.recipes[layout.first_recipe];
            constexpr auto term=sparse.terms[first.first_term];
            for (Index i=0;i<layout.recipe_count;++i) {
                const auto r=sparse.recipes[layout.first_recipe+i];
                if (r.term_count!=1 || r.constant!=0. || r.destination!=first.destination+i)
                    return false;
                const auto t=sparse.terms[r.first_term];
                if (t.scale!=term.scale || (t.b==invalid_node)!=(term.b==invalid_node))
                    return false;
            }
            return true;
        }();

        if constexpr (uniform) {
            static constexpr auto indices=[] {
                constexpr auto layout=sparse.layouts[Id];
                std::array<Index,layout.recipe_count> a{},b{};
                for (Index i=0;i<layout.recipe_count;++i) {
                    const auto t=sparse.terms[sparse.recipes[layout.first_recipe+i].first_term];
                    a[i]=t.a;b[i]=t.b;
                }
                return std::pair{a,b};
            }();
            auto* out=storage_.data()+first_recipe.destination;
            for (Index i=0;i<l.recipe_count;++i) {
                double v=storage_[indices.first[i]];
                if constexpr (first_term.b!=invalid_node) v*=storage_[indices.second[i]];
                if constexpr (first_term.scale!=1.) v*=first_term.scale;
                out[i]=v;
            }
        } else {
            constexpr Index first=first_recipe.first_term;
            constexpr Index end=[] {
                constexpr auto r=sparse.recipes[sparse.layouts[Id].first_recipe+sparse.layouts[Id].recipe_count-1];
                return r.first_term+r.term_count;
            }();
            static constexpr auto terms=[] {
                std::array<detail::Term,end-first> values{};
                for (Index i=0;i<values.size();++i) values[i]=sparse.terms[first+i];
                return values;
            }();
            static constexpr auto recipes=[] {
                constexpr auto layout=sparse.layouts[Id];
                std::array<detail::Recipe,layout.recipe_count> values{};
                for (Index i=0;i<values.size();++i) {
                    values[i]=sparse.recipes[layout.first_recipe+i];
                    values[i].first_term-=first;
                }
                return values;
            }();
            for (auto r:recipes) {
                double sum=r.constant;
                for (Index i=0;i<r.term_count;++i) {
                    const auto t=terms[r.first_term+i];
                    double v=storage_[t.a];
                    if (t.b!=invalid_node) v*=storage_[t.b];
                    sum+=t.scale*v;
                }
                storage_[r.destination]=sum;
            }
        }
    }

    template<NodeId Id,Index... I>
    auto gather(std::index_sequence<I...>) const {
        return std::array<double,sizeof...(I)>{component<Id,I>()...};
    }

    template<NodeId Id>
    void evaluate_special() {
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
                for (Index i=0;i<3;++i) for (Index j=0;j<3;++j) out[3*i+j]=c[3*j+i]*inv_det;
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
    void evaluate_node() {
        constexpr auto l=sparse.layouts[Id];
        if constexpr (l.special_offset!=invalid_node) evaluate_special<Id>();
        if constexpr (l.recipe_count>0) {
            if constexpr (l.recipe_count<=128)
                evaluate_recipes<Id>(std::make_index_sequence<l.recipe_count>{});
            else evaluate_large<Id>();
        }
    }

    template<Index... I>
    void evaluate_all(std::index_sequence<I...>) {
        (evaluate_node<plan.order[I]>(),...);
    }

    struct OutputEntry {
        Index index;
        detail::Component value;
    };

    template<NodeId Id,bool Fixed>
    static consteval auto output_entries() {
        constexpr auto size=plan.graph.nodes[Id].shape.size();
        constexpr auto count=[] {
            Index n=0;
            for (Index i=0;i<plan.graph.nodes[Id].shape.size();++i) {
                const auto c=sparse.components[plan.offset[Id]+i];
                if (c.fixed()==Fixed && (!Fixed || c.constant!=0.)) ++n;
            }
            return n;
        }();
        std::array<OutputEntry,count> result{};
        Index next=0;
        for (Index i=0;i<size;++i) {
            const auto c=sparse.components[plan.offset[Id]+i];
            if (c.fixed()==Fixed && (!Fixed || c.constant!=0.)) result[next++]={i,c};
        }
        return result;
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
    template<Index I>
    auto get() const {
        static_assert(I<plan.output_count);
        if (!valid_) throw std::logic_error("evaluate first");
        constexpr auto id=plan.outputs[I];
        using S=ShapeOf<plan.graph.nodes[id].shape>;
        Tensor<S> result;
        static constexpr auto dynamic=output_entries<id,false>();
        static constexpr auto fixed=output_entries<id,true>();
        for (const auto& e:dynamic) result[e.index]=storage_[e.value.slot];
        for (const auto& e:fixed) result[e.index]=e.value.constant;
        return result;
    }
};

template<class Definition>
auto compile(Definition) {
    static_assert(std::is_empty_v<Definition>,"compile expects a stateless graph definition");
    return Kernel<Definition>{};
}

} // namespace fem::tensor_expression
