#pragma once
#include "../plan.h"
#include <bit>
#include <cstdint>
#include <type_traits>
#include "dynamic_sparse_plan.h"
#include <vector>
#include "local_sum.h"

namespace fem::tensor_expression::detail {

template<Index Components,Index Terms,Index Width,Index TableSize>
class SparseBuilder {
    const Plan& plan_;
    static constexpr bool dynamic = Components == 0;
    using Storage = std::conditional_t<dynamic, DynamicSparsePlan, SparsePlan<Components,Terms>>;
    template<class T, Index N>
    using Buffer = std::conditional_t<dynamic, std::vector<T>, std::array<T,N>>;
    Storage result_{};
    // Global common-subexpression table. A hit is always verified against
    // all terms; a hash collision cannot merge different values.
    Buffer<Index,TableSize> table_{};
    Buffer<Index,Components> producer_{}; // recipe index + 1, or zero

public:
    // ---------------------------------------------------------------------
    // Interface for the sparse hooks of the operations (operations/)
    // ---------------------------------------------------------------------

    // Logical coefficient and local sum of products
    using Component=detail::Component;
    using Sum=LocalSum<Width>;

    // Graph of the plan
    constexpr const GraphData& graph() const { return plan_.graph; }

    // Number of coefficients of a node
    constexpr Index size(NodeId id) const { return plan_.graph.nodes[id].shape.size(); }

    // First coefficient of a node (its coefficients are contiguous)
    constexpr Component* components(NodeId id) {
        return result_.components.data()+plan_.offset[id];
    }

    // Coefficient i of a node
    constexpr Component& component(NodeId id,Index i) {
        return result_.components[plan_.offset[id]+i];
    }

    // Coefficient i of operand which of a node
    constexpr Component child(NodeId id,Index which,Index i) {
        return component(plan_.graph.child(id,which),i);
    }

    // Fresh numerical value slot
    constexpr Component new_slot() { return {result_.slot_count++,0.}; }

    // Coefficient structure of a nonlinear primitive (sin, inverse, ...).
    // Constant operands are folded if the operation can do so at compile
    // time. Otherwise the result gets dedicated value slots, which the kernel
    // fills by calling the primitive (NodeLayout::special_offset)
    template<class Op>
    constexpr void primitive(NodeId id,const Op& op) {
        const auto source=plan_.graph.child(id,0);
        const Index in_size=size(source),out_size=size(id);
        if (in_size>9 || out_size>9) throw std::logic_error("primitive operand too large");

        // Fold if every operand coefficient is a known constant
        bool fixed=true;
        for (Index i=0;i<in_size;++i) fixed&=component(source,i).fixed();
        if (fixed) {
            std::array<double,9> in{},out{};
            for (Index i=0;i<in_size;++i) in[i]=component(source,i).constant;
            if (op.fold(in.data(),out.data())) {
                for (Index i=0;i<out_size;++i) component(id,i)={invalid_node,out[i]};
                return;
            }
        }

        // Dedicated, contiguous value slots
        result_.layouts[id].special_offset=result_.slot_count;
        for (Index i=0;i<out_size;++i) component(id,i)=new_slot();
    }

    // Reduce a local sum to one coefficient: a constant, a forwarded slot or
    // a new recipe. Equal recipes are shared (global CSE)
    constexpr Component materialize(LocalSum<Width> sum) {
        sum.simplify();
        // Fuse pure linear scalings across nodes. Do not duplicate products
        // or expand a sum of products just to eliminate a temporary.
        bool linear_chain=false;
        for (Index i=0;i<sum.count;++i) {
            const auto& t=sum.terms[i];
            if (t.b==invalid_node && producer_[t.a]) {
                const auto& r=result_.recipes[producer_[t.a]-1];
                linear_chain|=r.constant==0. && r.term_count==1 &&
                              result_.terms[r.first_term].b==invalid_node;
            }
        }
        if (linear_chain) {
            LocalSum<Width> normalized;
            normalized.constant=sum.constant;
            for (Index i=0;i<sum.count;++i) {
                auto t=sum.terms[i];
                if (t.b==invalid_node) {
                    while (producer_[t.a]) {
                        const auto& r=result_.recipes[producer_[t.a]-1];
                        if (r.constant!=0. || r.term_count!=1) break;
                        const auto source=result_.terms[r.first_term];
                        if (source.b!=invalid_node) break;
                        t.a=source.a;
                        t.scale*=source.scale;
                    }
                    normalized.linear({t.a,0.},t.scale);
                } else normalized.add({t.a,0.},{t.b,0.},t.scale);
            }
            normalized.simplify();
            sum=normalized;
        }
        if (sum.count==0) return {invalid_node,sum.constant};
        // Identity, copies and multiplication by one forward the coefficient.
        // No runtime views are created: this is a compile-time slot assignment.
        if (sum.constant==0. && sum.count==1 && sum.terms[0].b==invalid_node && sum.terms[0].scale==1.)
            return {sum.terms[0].a,0.};

        Index bucket=sum.hash()%table_.size();
        for (;;) {
            const Index entry=table_[bucket];
            if (!entry) break;
            const auto& r=result_.recipes[entry-1];
            if (r.constant==sum.constant && r.term_count==sum.count) {
                bool equal=true;
                for (Index i=0;i<sum.count;++i)
                    if (!(result_.terms[r.first_term+i]==sum.terms[i])) { equal=false;break; }
                if (equal) return {r.destination,0.};
            }
            bucket=(bucket+1)%table_.size();
        }
        auto dst=new_slot();
        const Index entry=result_.recipe_count++;
        result_.recipes[entry]={dst.slot,result_.term_count,sum.count,sum.constant};
        for (Index i=0;i<sum.count;++i) result_.terms[result_.term_count++]=sum.terms[i];
        table_[bucket]=entry+1;
        producer_[dst.slot]=entry+1;
        return dst;
    }

private:
    // Coefficient structure of one node. The operation decides how its
    // coefficients follow from the operand coefficients (sparse hook); the
    // builder only records which recipes belong to the node
    constexpr void build_node(NodeId id) {
        auto& layout=result_.layouts[id];
        layout.first_recipe=result_.recipe_count;
        plan_.graph.nodes[id].visit([&](const auto& op) { op.sparse(*this,id); });
        layout.recipe_count=result_.recipe_count-layout.first_recipe;
    }

    // Only demanded coefficients survive. In particular a Hessian represented
    // by its upper triangle never requests the unused lower-triangle values.
    constexpr void remove_unused_slots() {
        Buffer<unsigned char,Components> live{};
        if constexpr (dynamic) live.resize(result_.slot_count);
        const auto mark=[&](Component c) { if (!c.fixed()) live[c.slot]=true; };
        for (Index i=0;i<plan_.output_count;++i) {
            const auto id=plan_.outputs[i];
            for (Index j=0;j<plan_.graph.nodes[id].shape.size();++j) mark(component(id,j));
        }
        for (Index i=0;i<plan_.graph.input_count;++i) {
            const auto id=plan_.graph.inputs[i];
            for (Index j=0;j<plan_.graph.nodes[id].shape.size();++j) mark(component(id,j));
        }
        for (Index i=plan_.count;i-- > 0;) {
            const auto id=plan_.order[i];
            auto& l=result_.layouts[id];
            if (l.special_offset!=invalid_node) {
                bool any=false;
                const Index size=plan_.graph.nodes[id].shape.size();
                for (Index j=0;j<size;++j) any|=live[l.special_offset+j];
                if (!any) { l.special_offset=invalid_node;continue; }
                // The native inverse is a single 3x3 operation.
                for (Index j=0;j<size;++j) live[l.special_offset+j]=true;
                const auto source=plan_.graph.child(id,0);
                for (Index j=0;j<plan_.graph.nodes[source].shape.size();++j) mark(component(source,j));
            }
            for (Index j=0;j<l.recipe_count;++j) {
                const auto& r=result_.recipes[l.first_recipe+j];
                if (!live[r.destination]) continue;
                for (Index k=0;k<r.term_count;++k) {
                    const auto& t=result_.terms[r.first_term+k];
                    live[t.a]=true;
                    if (t.b!=invalid_node) live[t.b]=true;
                }
            }
        }
        Buffer<Index,Components> remap{};
        if constexpr (dynamic) remap.resize(result_.slot_count);
        Index slots=0;
        for (Index i=0;i<result_.slot_count;++i) remap[i]=live[i]?slots++:invalid_node;
        for (auto& c:result_.components) if (!c.fixed()) c.slot=remap[c.slot];
        Index recipes=0,terms=0;
        for (Index i=0;i<plan_.count;++i) {
            auto& l=result_.layouts[plan_.order[i]];
            if (l.special_offset!=invalid_node) l.special_offset=remap[l.special_offset];
            const Index begin=l.first_recipe,count=l.recipe_count;
            l.first_recipe=recipes;
            for (Index j=0;j<count;++j) {
                auto r=result_.recipes[begin+j];
                if (!live[r.destination]) continue;
                r.destination=remap[r.destination];
                const Index source=r.first_term;
                r.first_term=terms;
                for (Index k=0;k<r.term_count;++k) {
                    auto t=result_.terms[source+k];
                    t.a=remap[t.a];
                    if (t.b!=invalid_node) t.b=remap[t.b];
                    result_.terms[terms++]=t;
                }
                result_.recipes[recipes++]=r;
            }
            l.recipe_count=recipes-l.first_recipe;
        }
        result_.slot_count=slots;result_.recipe_count=recipes;result_.term_count=terms;
    }

public:
    constexpr explicit SparseBuilder(const Plan& p):plan_(p) {
        if constexpr (dynamic) {
            if (max_terms_per_entry(p) > Width)
                throw std::logic_error("dynamic contraction width exceeded");
            result_.components.resize(p.storage_size);
            result_.recipes.resize(p.storage_size);
            result_.terms.resize(term_capacity(p));
            producer_.resize(p.storage_size);
            table_.resize(2*p.storage_size+1);
        }
    }
    constexpr SparseBuilder(const Plan& p,const SparsePlan<Components,Terms>& raw):plan_(p),result_(raw) {}
    constexpr auto build() {
        for (Index i=0;i<plan_.count;++i) build_node(plan_.order[i]);
        return result_;
    }
    auto build_and_prune() requires(dynamic) {
        for (Index i=0;i<plan_.count;++i) build_node(plan_.order[i]);
        remove_unused_slots();
        return std::move(result_);
    }
    constexpr auto prune() {
        remove_unused_slots();
        return result_;
    }
};

} // namespace fem::tensor_expression::detail
