#pragma once
#include "sparsity.h"
#include <bit>
#include <iomanip>
#include <limits>
#include <map>
#include <ostream>
#include <string>
#include <tuple>
#include <vector>

namespace fem::tensor_expression::detail {

// Experimental source backend. Each primitive is a single SSA node;
// recipes and tensor storage are used only during lowering, never in the
// generated numerical function.
class ScalarGraph {
public:
    enum class Op { input, constant, add, multiply, divide, negate, sin, cos, exp, sqrt };
    struct Node {
        Op op;
        Index a,b;
        double value;
    };
private:
    std::vector<Node> nodes_;
    std::map<std::tuple<Op,Index,Index,std::uint64_t>,Index> unique_;
public:
    Index make(Op op,Index a=0,Index b=0,double value=0.) {
        if ((op==Op::add || op==Op::multiply) && a>b) std::swap(a,b);
        const auto key=std::tuple{op,a,b,std::bit_cast<std::uint64_t>(value)};
        const auto [it,inserted]=unique_.try_emplace(key,nodes_.size());
        if (inserted) nodes_.push_back({op,a,b,value});
        return it->second;
    }

    Index constant(double v) { return make(Op::constant,0,0,v); }
    Index add(Index a,Index b) { return make(Op::add,a,b); }
    Index mul(Index a,Index b) { return make(Op::multiply,a,b); }
    Index div(Index a,Index b) { return make(Op::divide,a,b); }
    Index negate(Index a) { return make(Op::negate,a); }
    Index scale(Index a,double s) {
        if (s==1.) return a;
        if (s==-1.) return negate(a);
        return mul(constant(s),a);
    }
    const auto& nodes() const { return nodes_; }

    // Only demanded nodes appear in the generated function.
    std::vector<bool> live(const std::vector<std::vector<Index>>& outputs) const {
        std::vector<bool> used(nodes_.size());
        for (const auto& output:outputs) for (Index n:output) used.at(n)=true;
        for (Index i=nodes_.size();i-- > 0;) if (used[i]) {
            const auto& n=nodes_[i];
            if (n.op==Op::input || n.op==Op::constant) continue;
            used[n.a]=true;
            if (n.op==Op::add || n.op==Op::multiply || n.op==Op::divide)
                used[n.b]=true;
        }
        return used;
    }
};

struct ScalarProgram {
    ScalarGraph graph;
    Index inputs=0;
    std::vector<std::vector<Index>> outputs;
    // Five boundaries describe four adjacent, complete scalar recipes.
    // These are annotations only: neither values nor dependencies change.
    std::vector<std::array<Index,5>> schedule_groups;
};

// Lower one already optimized tensor plan. Flatten products and additions
// into separate nodes and apply global primitive CSE. No algebraic expansion
// or reassociation of the existing summation order is needed.
template<class Definition>
ScalarProgram lower_scalar() {
    static constexpr auto plan=make_plan<Definition>();
    static constexpr auto sparse=make_sparse_plan<Definition>();
    ScalarProgram result;
    result.inputs=plan.graph.input_count;
    auto& g=result.graph;
    using Op=ScalarGraph::Op;
    std::vector<Index> slots(sparse.slot_count,invalid_node);
    const auto slot=[&](Index n) {
        if (slots.at(n)==invalid_node) throw std::logic_error("undefined scalar slot");
        return slots[n];
    };
    const auto component=[&](NodeId id,Index i) {
        const auto c=sparse.components[plan.offset[id]+i];
        return c.fixed()?g.constant(c.constant):slot(c.slot);
    };
    for (Index i=0;i<result.inputs;++i) {
        const auto id=plan.graph.inputs[i];
        for (Index j=0;j<plan.graph.nodes[id].shape.size();++j) {
            const auto c=sparse.components[plan.offset[id]+j];
            slots.at(c.slot)=g.make(Op::input,i,j);
        }
    }
    const auto term=[&](Index i) {
        const auto t=sparse.terms[i];
        Index value=slot(t.a);
        if (t.b!=invalid_node) value=g.mul(value,slot(t.b));
        return g.scale(value,t.scale);
    };
    for (Index i=0;i<plan.count;++i) {
        const auto id=plan.order[i];
        const auto& node=plan.graph.nodes[id];
        const auto layout=sparse.layouts[id];
        if (layout.special_offset!=invalid_node) {
            const auto in=plan.graph.child(id,0);
            const auto out=layout.special_offset;
            if (node.op==Operation::inverse || node.op==Operation::determinant) {
                std::array<Index,9> a{},c{};
                for (Index j=0;j<9;++j) a[j]=component(in,j);
                for (Index j=0;j<9;++j) {
                    const Index r=j/3,k=j%3;
                    const Index r1=3*((r+1)%3),r2=3*((r+2)%3);
                    const Index k1=(k+1)%3,k2=(k+2)%3;
                    c[j]=g.add(g.mul(a[r1+k1],a[r2+k2]),
                               g.negate(g.mul(a[r1+k2],a[r2+k1])));
                }
                const auto det=g.add(g.add(g.mul(a[0],c[0]),g.mul(a[1],c[1])),g.mul(a[2],c[2]));
                if (node.op==Operation::determinant) slots[out]=det;
                else {
                    const auto inv=g.div(g.constant(1.),det);
                    for (Index j=0;j<9;++j) slots[out+j]=g.mul(c[(j%3)*3+j/3],inv);
                }
            } else {
                const auto a=component(in,0);
                switch (node.op) {
                case Operation::reciprocal: slots[out]=g.div(g.constant(1.),a);break;
                case Operation::sin: slots[out]=g.make(Op::sin,a);break;
                case Operation::cos: slots[out]=g.make(Op::cos,a);break;
                case Operation::exp: slots[out]=g.make(Op::exp,a);break;
                case Operation::sqrt: slots[out]=g.make(Op::sqrt,a);break;
                default: throw std::logic_error("scalar source lowering: unsupported primitive");
                }
            }
        }
        // Only fully populated primal matrix products with neighboring
        // coefficients in the same row. Do not mix sparse derivative recipes.
        const bool dense_matmul=node.op==Operation::matmul &&
            node.axes.rank==0 && node.shape.rank==2 &&
            layout.recipe_count==node.shape.size() &&
            node.shape.dims[1]>=4 && node.shape.dims[1]%4==0;
        std::array<Index,5> boundaries{};
        for (Index j=0;j<layout.recipe_count;++j) {
            if (dense_matmul) boundaries[j%4]=g.nodes().size();
            const auto r=sparse.recipes[layout.first_recipe+j];
            auto sum=term(r.first_term);
            if (r.constant!=0.) sum=g.add(g.constant(r.constant),sum);
            for (Index k=1;k<r.term_count;++k) sum=g.add(sum,term(r.first_term+k));
            slots[r.destination]=sum;
            if (dense_matmul && j%4==3) {
                boundaries[4]=g.nodes().size();
                result.schedule_groups.push_back(boundaries);
            }
        }
    }
    for (Index i=0;i<plan.output_count;++i) {
        const auto id=plan.outputs[i];
        auto& dst=result.outputs.emplace_back();
        for (Index j=0;j<plan.graph.nodes[id].shape.size();++j)
            dst.push_back(component(id,j));
    }
    return result;
}

// Interleave four adjacent output recipes. Each lane maintains its original
// internal order; only independent ready nodes with the same operation are
// emitted together. The bounded group avoids a graph-wide live-value explosion.
inline std::vector<Index> scalar_schedule(const ScalarProgram& p,bool scheduled) {
    using Op=ScalarGraph::Op;
    const auto& nodes=p.graph.nodes();
    std::vector<Index> order;
    order.reserve(nodes.size());
    std::vector<bool> emitted(nodes.size());
    const auto emit=[&](Index i) { order.push_back(i);emitted[i]=true; };
    const auto ready=[&](Index i) {
        const auto& n=nodes[i];
        if (n.op==Op::input || n.op==Op::constant) return true;
        if (!emitted[n.a]) return false;
        return (n.op!=Op::add && n.op!=Op::multiply && n.op!=Op::divide)
            || emitted[n.b];
    };
    Index cursor=0;
    if (scheduled) for (const auto& group:p.schedule_groups) {
        if (group[0]<cursor) throw std::logic_error("overlapping scalar schedule groups");
        while (cursor<group[0]) emit(cursor++);
        std::array<Index,4> next{group[0],group[1],group[2],group[3]};
        while (true) {
            std::array<bool,4> can_emit{};
            Index first=4;
            bool pending=false;
            for (Index lane=0;lane<4;++lane) {
                if (next[lane]==group[lane+1]) continue;
                pending=true;
                if (ready(next[lane])) {
                    can_emit[lane]=true;
                    if (first==4) first=lane;
                }
            }
            if (!pending) break;
            if (first==4) throw std::logic_error("scalar schedule dependency cycle");
            const auto op=nodes[next[first]].op;
            for (Index lane=0;lane<4;++lane)
                if (can_emit[lane] && nodes[next[lane]].op==op) emit(next[lane]++);
        }
        cursor=group[4];
    }
    while (cursor<nodes.size()) emit(cursor++);
    if (order.size()!=nodes.size()) throw std::logic_error("incomplete scalar schedule");
    // Check actual emitted dependencies, not just the group annotations.
    std::fill(emitted.begin(),emitted.end(),false);
    for (Index i:order) {
        if (emitted[i] || !ready(i)) throw std::logic_error("invalid scalar schedule");
        emitted[i]=true;
    }
    return order;
}

struct ScalarSourceStats {
    Index nodes=0,loads=0,constants=0,arithmetic=0,stores=0;
};

// Generate ordinary C++ with one const double for each live scalar node,
// followed by direct unrolled writes (or additions for element assembly).
inline ScalarSourceStats emit_scalar_cpp(std::ostream& out,const ScalarProgram& p,
                                        const std::string& name,bool accumulate=false,bool scheduled=false) {
    using Op=ScalarGraph::Op;
    const auto used=p.graph.live(p.outputs);
    const auto& nodes=p.graph.nodes();
    ScalarSourceStats stats;
    auto v=[](Index i) { return "v"+std::to_string(i); };
    out<<"static void "<<name<<"(";
    for (Index i=0;i<p.inputs;++i) out<<(i?", ":"")<<"const double* in"<<i;
    for (Index i=0;i<p.outputs.size();++i) out<<(p.inputs||i?", ":"")<<"double* out"<<i;
    out<<") {\n";
    out<<std::setprecision(std::numeric_limits<double>::max_digits10)<<std::showpoint;
    for (Index i:scalar_schedule(p,scheduled)) if (used[i]) {
        const auto& n=nodes[i];
        ++stats.nodes;
        out<<"    const double "<<v(i)<<" = ";
        switch (n.op) {
        case Op::input: out<<"in"<<n.a<<"["<<n.b<<"]";++stats.loads;break;
        case Op::constant: out<<n.value;++stats.constants;break;
        case Op::add: out<<v(n.a)<<" + "<<v(n.b);++stats.arithmetic;break;
        case Op::multiply: out<<v(n.a)<<" * "<<v(n.b);++stats.arithmetic;break;
        case Op::divide: out<<v(n.a)<<" / "<<v(n.b);++stats.arithmetic;break;
        case Op::negate: out<<"-"<<v(n.a);++stats.arithmetic;break;
        case Op::sin: out<<"std::sin("<<v(n.a)<<")";++stats.arithmetic;break;
        case Op::cos: out<<"std::cos("<<v(n.a)<<")";++stats.arithmetic;break;
        case Op::exp: out<<"std::exp("<<v(n.a)<<")";++stats.arithmetic;break;
        case Op::sqrt: out<<"std::sqrt("<<v(n.a)<<")";++stats.arithmetic;break;
        }
        out<<";\n";
    }
    for (Index i=0;i<p.outputs.size();++i) for (Index j=0;j<p.outputs[i].size();++j) {
        out<<"    out"<<i<<"["<<j<<"] "<<(accumulate?"+=":"=")<<" "<<v(p.outputs[i][j])<<";\n";
        ++stats.stores;
    }
    out<<"}\n";
    return stats;
}
} // namespace fem::tensor_expression::detail
