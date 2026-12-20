#pragma once
#include "plan.h"
#include "kernels.h"
#include <bit>
#include <cstdint>
#include <vector>
#include <type_traits>

namespace fem::tensor_expression::detail {

// A logical component is either a known constant or the index of a numerical
// value. Equal indices prove equal coefficients, including across copies.
struct Component {
    Index slot=invalid_node;
    double constant=0.;
    constexpr bool fixed() const { return slot==invalid_node; }
};

struct Term {
    Index a=invalid_node,b=invalid_node; // b absent: linear term
    double scale=0.;
    constexpr bool operator==(const Term&) const=default;
};

struct Recipe {
    Index destination=0,first_term=0,term_count=0;
    double constant=0.;
};

struct NodeLayout {
    Index first_recipe=0,recipe_count=0;
    Index special_offset=invalid_node;
};

template<Index Components,Index Terms>
struct SparsePlan {
    std::array<Component,Components> components{};
    std::array<Recipe,Components> recipes{};
    std::array<Term,Terms> terms{};
    std::array<NodeLayout,max_nodes> layouts{};
    Index slot_count=0,recipe_count=0,term_count=0;
};

// Heap-backed storage for the offline source generator. The existing
// constexpr evaluator retains exactly the same fixed-size storage.
struct DynamicSparsePlan {
    std::vector<Component> components;
    std::vector<Recipe> recipes;
    std::vector<Term> terms;
    std::array<NodeLayout,max_nodes> layouts{};
    Index slot_count=0,recipe_count=0,term_count=0;
};
constexpr bool special(Operation op) {
    return op==Operation::inverse || op==Operation::determinant ||
           op==Operation::reciprocal || op==Operation::sin || op==Operation::cos ||
           op==Operation::exp || op==Operation::sqrt || op==Operation::sinc2 || op==Operation::cosc2;
}

template<Index Width>
struct LocalSum {
    std::array<Term,Width> terms{};
    Index count=0;
    double constant=0.;

    constexpr void add(Component a,Component b,double scale=1.) {
        if ((a.fixed() && a.constant==0.) || (b.fixed() && b.constant==0.) || scale==0.) return;
        if (a.fixed() && b.fixed()) {
            constant+=scale*a.constant*b.constant;
            return;
        }
        if (a.fixed()) { scale*=a.constant; a=b; b={invalid_node,1.}; }
        if (b.fixed()) { scale*=b.constant; b.slot=invalid_node; }
        if (b.slot!=invalid_node && a.slot>b.slot) std::swap(a,b);
        // Keep terms ordered by their input slots. This recognizes symmetric
        // contractions and repeated blocks without an arithmetic expression DAG.
        Index i=0;
        for (;i<count;++i) {
            auto& t=terms[i];
            if (t.a==a.slot && t.b==b.slot) { t.scale+=scale;return; }
            if (t.a>a.slot || (t.a==a.slot && t.b>b.slot)) break;
        }
        if (count==Width) throw std::logic_error("local contraction capacity exceeded");
        for (Index j=count;j>i;--j) terms[j]=terms[j-1];
        terms[i]={a.slot,b.slot,scale};
        ++count;
    }

    constexpr void linear(Component a,double scale=1.) { add(a,{invalid_node,1.},scale); }

    constexpr void simplify() {
        Index out=0;
        for (Index i=0;i<count;++i) if (terms[i].scale!=0.) terms[out++]=terms[i];
        count=out;
        if (constant==0.) constant=0.; // canonicalize negative zero
    }

    constexpr std::uint64_t hash() const {
        std::uint64_t h=0xcbf29ce484222325ULL;
        const auto mix=[&](std::uint64_t x) { h=(h^x)*0x100000001b3ULL; };
        mix(std::bit_cast<std::uint64_t>(constant));mix(count);
        for (Index i=0;i<count;++i) {
            mix(terms[i].a);mix(terms[i].b);mix(std::bit_cast<std::uint64_t>(terms[i].scale));
        }
        return h;
    }
};

template<Index Components,Index Terms,Index Width,Index TableSize>
class SparseBuilder {
    const Plan& plan_;
    static constexpr bool dynamic=Components==0;
    using Storage=std::conditional_t<dynamic,DynamicSparsePlan,SparsePlan<Components,Terms>>;
    template<class T,Index N> using Buffer=std::conditional_t<dynamic,std::vector<T>,std::array<T,N>>;
    Storage result_{};
    // Global common-subexpression table. A hit is always verified against
    // all terms; a hash collision cannot merge different values.
    Buffer<Index,TableSize> table_{};
    Buffer<Index,Components> producer_{}; // recipe index + 1, or zero

    constexpr Component& component(NodeId id,Index i) {
        return result_.components[plan_.offset[id]+i];
    }

    constexpr Component child(NodeId id,Index which,Index i) {
        return component(plan_.graph.child(id,which),i);
    }

    constexpr Component new_slot() { return {result_.slot_count++,0.}; }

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

    constexpr Component structural_component(NodeId id,Index i) {
        const auto& n=plan_.graph.nodes[id];
        switch (n.op) {
        case Operation::swap_axes: {
            const auto& in=plan_.graph.nodes[plan_.graph.child(id,0)].shape;
            Index remaining=i;
            std::array<Index,Dimensions::max_rank> coordinates{};
            for (Index j=n.shape.rank;j-- > 0;) {
                coordinates[j]=remaining%n.shape.dims[j];remaining/=n.shape.dims[j];
            }
            std::swap(coordinates[n.p],coordinates[n.q]);
            Index source=0;
            for (Index j=0;j<in.rank;++j) source=source*in.dims[j]+coordinates[j];
            return child(id,0,source);
        }
        case Operation::diagonal: case Operation::symmetric: {
            const Index stride=n.shape.size()/(n.p*n.p);
            const Index row=(i/stride)/n.p,col=(i/stride)%n.p,k=i%stride;
            if (n.op==Operation::diagonal)
                return row==col ? child(id,0,row*stride+k) : Component{};
            return child(id,0,(std::min(row,col)*n.p+std::max(row,col))*stride+k);
        }
        case Operation::concatenate: {
            Index inner=1;
            for (Index j=n.p+1;j<n.shape.rank;++j) inner*=n.shape.dims[j];
            const Index row_size=n.shape.dims[n.p]*inner;
            const Index row=i/row_size;
            Index within=i%row_size;
            for (Index j=0;j<n.child_count;++j) {
                const Index width=plan_.graph.nodes[plan_.graph.child(id,j)].shape.dims[n.p]*inner;
                if (within<width) return child(id,j,row*width+within);
                within-=width;
            }
            throw std::logic_error("invalid concatenation index");
        }
        default: throw std::logic_error("not a structural node");
        }
    }

    constexpr void build_special(NodeId id) {
        const auto& n=plan_.graph.nodes[id];
        const auto source=plan_.graph.child(id,0);
        const Index size=plan_.graph.nodes[source].shape.size();
        bool fixed=true;
        for (Index i=0;i<size;++i) fixed&=component(source,i).fixed();
        // Polynomial/rational primitives can be folded portably in C++20.
        if (fixed && (n.op==Operation::inverse || n.op==Operation::determinant)) {
            std::array<double,9> a{};
            for (Index i=0;i<9;++i) a[i]=component(source,i).constant;
            const auto c=cofactors(a.data());
            const double det=determinant3(a.data(),c);
            if (n.op==Operation::determinant) { component(id,0)={invalid_node,det};return; }
            if (det!=0.) {
                for (Index i=0;i<3;++i) for (Index j=0;j<3;++j)
                    component(id,3*i+j)={invalid_node,c[3*j+i]/det};
                return;
            }
        }
        if (fixed && n.op==Operation::reciprocal && component(source,0).constant!=0.) {
            component(id,0)={invalid_node,1./component(source,0).constant};return;
        }
        result_.layouts[id].special_offset=result_.slot_count;
        for (Index i=0;i<n.shape.size();++i) component(id,i)=new_slot();
    }

    constexpr void build_node(NodeId id) {
        const auto& n=plan_.graph.nodes[id];
        auto& layout=result_.layouts[id];
        layout.first_recipe=result_.recipe_count;
        if (special(n.op)) { build_special(id);return; }

        const Index size=n.shape.size();
        auto* dst=result_.components.data()+plan_.offset[id];
        if (is_bilinear(n.op)) {
            const auto* a=result_.components.data()+plan_.offset[plan_.graph.child(id,0)];
            const auto* b=result_.components.data()+plan_.offset[plan_.graph.child(id,1)];
            const Index axes=n.axes.size(), base_count=size/axes;
            // Decode each derivative coordinate once for all primal entries.
            for (Index d=0;d<axes;++d) {
                const auto ix=operand_indices(n,d);
                for (Index i=0;i<base_count;++i) {
                    LocalSum<Width> sum;
                    contraction_terms(n.op,n.left,n.right,i,[&](Index j,Index k,double scale) {
                        sum.add(a[j*ix.left_stride+ix.left],b[k*ix.right_stride+ix.right],scale);
                    });
                    dst[i*axes+d]=materialize(sum);
                }
            }
        } else if (n.op==Operation::add || n.op==Operation::negate) {
            const auto* a=result_.components.data()+plan_.offset[plan_.graph.child(id,0)];
            const auto* b=n.op==Operation::add
                ? result_.components.data()+plan_.offset[plan_.graph.child(id,1)] : nullptr;
            for (Index i=0;i<size;++i) {
                LocalSum<Width> sum;
                sum.linear(a[i],b?1.:-1.);
                if (b) sum.linear(b[i]);
                dst[i]=materialize(sum);
            }
        } else {
            switch (n.op) {
            case Operation::variable:
                for (Index i=0;i<size;++i) dst[i]=new_slot();
                break;
            case Operation::zero: case Operation::constant:
                for (Index i=0;i<size;++i) dst[i]={invalid_node,n.value};
                break;
            case Operation::identity: case Operation::unit_derivative: {
                const Index width=n.op==Operation::identity?n.shape.dims[0]:n.p;
                for (Index i=0;i<size;++i) dst[i]={invalid_node,double(i/width==i%width)};
                break;
            }
            case Operation::slice: case Operation::reshape: {
                const auto* a=result_.components.data()+plan_.offset[plan_.graph.child(id,0)];
                for (Index i=0;i<size;++i) dst[i]=a[i+n.p];
                break;
            }
            case Operation::stack: {
                Index offset=0;
                for (Index j=0;j<n.child_count;++j) {
                    const auto cid=plan_.graph.child(id,j);
                    const auto* a=result_.components.data()+plan_.offset[cid];
                    const Index count=plan_.graph.nodes[cid].shape.size();
                    for (Index k=0;k<count;++k) dst[offset++]=a[k];
                }
                break;
            }
            default:
                for (Index i=0;i<size;++i) dst[i]=structural_component(id,i);
                break;
            }
        }
        layout.recipe_count=result_.recipe_count-layout.first_recipe;
    }

    // Only demanded coefficients survive. In particular a Hessian represented
    // by its upper triangle never requests the unused lower-triangle values.
    constexpr void remove_unused_slots() {
        Buffer<unsigned char,Components> live{};
        if constexpr(dynamic) live.resize(result_.slot_count);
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
        if constexpr(dynamic) remap.resize(result_.slot_count);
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
        if constexpr(dynamic) {
            if (max_terms_per_entry(p)>Width) throw std::logic_error("dynamic contraction width exceeded");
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
    constexpr auto prune() {
        remove_unused_slots();
        return result_;
    }
    auto build_and_prune() requires(dynamic) {
        for (Index i=0;i<plan_.count;++i) build_node(plan_.order[i]);
        remove_unused_slots();
        return std::move(result_);
    }
};

template<class Definition>
consteval auto make_sparse_plan() {
    constexpr auto p=make_plan<Definition>();
    // There can be at most one recipe per logical component, so the global
    // hash table is always less than half full.
    using Builder=SparseBuilder<p.storage_size,term_capacity(p),max_terms_per_entry(p),2*p.storage_size+1>;
    // Keep forward coefficient analysis and backwards demand analysis separate
    // constexpr evaluations, rather than exhausting a single evaluator budget.
    constexpr auto raw=Builder(p).build();
    return Builder(p,raw).prune();
}

} // namespace fem::tensor_expression::detail
