#pragma once
#include "sparsity.h"
#include <bit>
#include <iomanip>
#include <limits>
#include <map>
#include <memory>
#include <ostream>
#include <string>
#include <tuple>
#include <vector>

namespace fem::tensor_expression::detail {

// Experimental source backend. Each primitive is a single SSA node;
// recipes and tensor storage are used only during lowering in flat mode.
// Hybrid mode retains proven dense matrix products as separate kernels.
class ScalarGraph {
public:
    enum class Op { input, constant, add, multiply, divide, negate, sin, cos, exp, sqrt, sinc2, cosc2, matrix_entry };
    struct Node {
        Op op;
        Index a,b;
        double value;
    };
    struct MatrixProduct {
        Index rows,inner,cols;
        std::vector<Index> left,right;
        bool upper_triangle=false;
    };
private:
    std::vector<Node> nodes_;
    std::vector<MatrixProduct> matrices_;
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
    const auto& matrices() const { return matrices_; }

    std::vector<Index> matrix_product(MatrixProduct product) {
        const Index id=matrices_.size();
        const Index count=product.rows*product.cols;
        matrices_.push_back(std::move(product));
        std::vector<Index> result(count,invalid_node);
        const auto& m=matrices_.back();
        for (Index i=0;i<m.rows;++i)
            for (Index j=m.upper_triangle?i:0;j<m.cols;++j)
                result[i*m.cols+j]=make(Op::matrix_entry,id,i*m.cols+j);
        return result;
    }

    // Only demanded nodes appear in the generated function.
    std::vector<bool> live(const std::vector<std::vector<Index>>& outputs) const {
        std::vector<bool> used(nodes_.size());
        for (const auto& output:outputs) for (Index n:output) used.at(n)=true;
        for (Index i=nodes_.size();i-- > 0;) if (used[i]) {
            const auto& n=nodes_[i];
            if (n.op==Op::input || n.op==Op::constant) continue;
            if (n.op==Op::matrix_entry) {
                const auto& m=matrices_[n.a];
                for (auto v:m.left) used[v]=true;
                for (auto v:m.right) used[v]=true;
                continue;
            }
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
template<class Sparse>
ScalarProgram lower_scalar_plan(const Plan& plan,const Sparse& sparse,bool hybrid=false) {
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
                case Operation::sinc2: slots[out]=g.make(Op::sinc2,a,node.p);break;
                case Operation::cosc2: slots[out]=g.make(Op::cosc2,a,node.p);break;
                default: throw std::logic_error("scalar source lowering: unsupported primitive");
                }
            }
        }
        // A dense primal product is cheaper to execute as a small matrix
        // kernel than as hundreds of individually scheduled scalar sums.
        // Match every demanded sparse recipe before replacing it. The dense
        // full and upper-triangular cases are supported; structural zeros,
        // merged products, scales and other partial demands fall back.
        if (hybrid && node.op==Operation::matmul && node.axes.rank==0 &&
            node.left.rank==2 && node.right.rank==2) {
            const Index rows=node.left.dims[0],inner=node.left.dims[1],cols=node.right.dims[1];
            // The sparse plan proves which coefficients are demanded. A
            // symmetric() consumer can request exactly the upper triangle.
            // No symmetry of arbitrary matrix inputs is inferred here.
            const bool upper=rows==cols && rows>1 && layout.recipe_count==rows*(rows+1)/2;
            if ((upper || layout.recipe_count==rows*cols) && rows*inner*cols>=256 && cols>=4) {
                const auto a=plan.graph.child(id,0),b=plan.graph.child(id,1);
                const auto entry=[&](NodeId cid,Index j) {
                    return sparse.components[plan.offset[cid]+j];
                };
                bool dense=true;
                Index recipe_index=layout.first_recipe;
                for (Index r=0;r<rows && dense;++r) for (Index c=upper?r:0;c<cols && dense;++c) {
                    const auto recipe=sparse.recipes[recipe_index++];
                    const auto dst=entry(id,r*cols+c);
                    dense=!dst.fixed() && dst.slot==recipe.destination &&
                          recipe.constant==0. && recipe.term_count==inner;
                    for (Index k=0;k<inner && dense;++k) {
                        auto x=entry(a,r*inner+k),y=entry(b,k*cols+c);
                        if (x.fixed() || y.fixed()) { dense=false;break; }
                        if (x.slot>y.slot) std::swap(x,y);
                        bool found=false;
                        for (Index t=0;t<recipe.term_count;++t) {
                            const auto term=sparse.terms[recipe.first_term+t];
                            found|=term.a==x.slot && term.b==y.slot && term.scale==1.;
                        }
                        dense&=found;
                    }
                }
                if (dense) {
                    ScalarGraph::MatrixProduct product{rows,inner,cols,{},{},upper};
                    for (Index j=0;j<rows*inner;++j) product.left.push_back(component(a,j));
                    for (Index j=0;j<inner*cols;++j) product.right.push_back(component(b,j));
                    const auto values=g.matrix_product(std::move(product));
                    for (Index j=0;j<values.size();++j)
                        if (values[j]!=invalid_node) slots[entry(id,j).slot]=values[j];
                    continue;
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

template<class Definition>
ScalarProgram lower_scalar(bool hybrid=false) {
    static constexpr auto plan=make_plan<Definition>();
    static constexpr auto sparse=make_sparse_plan<Definition>();
    return lower_scalar_plan(plan,sparse,hybrid);
}

// Large graphs need not consume a C++ constexpr evaluation budget. This is
// used only by the offline generator, never by the numerical kernel.
template<class Definition>
ScalarProgram lower_scalar_offline(bool hybrid=false) {
    auto plan=make_plan_offline<Definition>();
    auto builder=std::make_unique<SparseBuilder<0,0,64,0>>(*plan);
    auto sparse=builder->build_and_prune();
    return lower_scalar_plan(*plan,sparse,hybrid);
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
        if (n.op==Op::matrix_entry) {
            const auto& m=p.graph.matrices()[n.a];
            for (auto v:m.left) if (!emitted[v]) return false;
            for (auto v:m.right) if (!emitted[v]) return false;
            return true;
        }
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

// Recognize a terminal dense product with optional per-entry additions
// and one shared scalar factor. The output may be transposed. Nothing may
// consume the product elsewhere, so it need not have a full result buffer.
struct MatrixEpilogue {
    Index matrix=invalid_node,scale=invalid_node;
    bool transpose=false;
    std::vector<Index> extra;
    std::vector<std::vector<Index>> roots;
};

inline MatrixEpilogue find_matrix_epilogue(const ScalarProgram& p) {
    using Op=ScalarGraph::Op;
    if (p.outputs.size()!=1) return {};
    const auto& nodes=p.graph.nodes();
    const auto& matrices=p.graph.matrices();
    const auto& output=p.outputs[0];
    for (Index id=0;id<matrices.size();++id) {
        const auto& m=matrices[id];
        if (m.upper_triangle || output.size()!=m.rows*m.cols) continue;
        for (bool transpose:{false,true}) {
            MatrixEpilogue result;
            result.matrix=id;
            result.transpose=transpose;
            result.extra.resize(output.size(),invalid_node);
            bool match=true;
            for (Index i=0;i<output.size() && match;++i) {
                const Index entry=transpose?(i%m.rows)*m.cols+i/m.rows:i;
                const auto is_entry=[&](Index n) {
                    const auto& a=nodes[n];
                    return a.op==Op::matrix_entry && a.a==id && a.b==entry;
                };
                const auto match_sum=[&](Index n,Index& extra) {
                    if (is_entry(n)) return true;
                    const auto& a=nodes[n];
                    if (a.op!=Op::add) return false;
                    if (is_entry(a.a)) { extra=a.b;return true; }
                    if (is_entry(a.b)) { extra=a.a;return true; }
                    return false;
                };
                Index scale=invalid_node;
                auto& extra=result.extra[i];
                const auto& n=nodes[output[i]];
                if (!match_sum(output[i],extra)) {
                    if (n.op!=Op::multiply) { match=false;break; }
                    if (match_sum(n.a,extra)) scale=n.b;
                    else if (match_sum(n.b,extra)) scale=n.a;
                    else { match=false;break; }
                }
                if (i==0) result.scale=scale;
                else if (scale!=result.scale) match=false;
            }
            if (!match) continue;
            auto& roots=result.roots.emplace_back();
            roots.insert(roots.end(),m.left.begin(),m.left.end());
            roots.insert(roots.end(),m.right.begin(),m.right.end());
            if (result.scale!=invalid_node) roots.push_back(result.scale);
            for (auto v:result.extra) if (v!=invalid_node) roots.push_back(v);
            const auto used=p.graph.live(result.roots);
            bool shared=false;
            for (Index i=0;i<nodes.size();++i)
                if (used[i] && nodes[i].op==Op::matrix_entry && nodes[i].a==id) shared=true;
            if (!shared) return result;
        }
    }
    return {};
}

struct ScalarSourceStats {
    Index nodes=0,loads=0,constants=0,arithmetic=0,stores=0;
    Index matrix_products=0,matrix_arithmetic=0,fused_epilogues=0,epilogue_arithmetic=0;
    Index triangular_products=0;
};

// Generate ordinary C++ with one const double for each live scalar node,
// followed by direct unrolled writes (or additions for element assembly).
inline ScalarSourceStats emit_scalar_cpp(std::ostream& out,const ScalarProgram& p,
                                        const std::string& name,bool accumulate=false,bool scheduled=false,bool fuse_output=false,
                                        Index symmetric_output=invalid_node,bool external=false) {
    using Op=ScalarGraph::Op;
    const auto epilogue=fuse_output?find_matrix_epilogue(p):MatrixEpilogue{};
    const bool fused=epilogue.matrix!=invalid_node;
    Index symmetric_size=0;
    if (symmetric_output!=invalid_node) {
        if (fused || symmetric_output>=p.outputs.size())
            throw std::logic_error("invalid symmetric accumulation output");
        const auto& output=p.outputs[symmetric_output];
        while (symmetric_size*symmetric_size<output.size()) ++symmetric_size;
        if (symmetric_size*symmetric_size!=output.size())
            throw std::logic_error("symmetric accumulation requires square output");
        for (Index i=0;i<symmetric_size;++i) for (Index j=0;j<i;++j)
            if (output[i*symmetric_size+j]!=output[j*symmetric_size+i])
                throw std::logic_error("symmetric accumulation requires equal output entries");
    }
    const auto used=p.graph.live(fused?epilogue.roots:p.outputs);
    const auto& nodes=p.graph.nodes();
    ScalarSourceStats stats;
    auto v=[](Index i) { return "v"+std::to_string(i); };
    if (!p.graph.matrices().empty()) out<<R"(
template<std::size_t Rows, std::size_t Inner, std::size_t Cols, bool Upper>
#if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#elif defined(_MSC_VER)
__declspec(noinline)
#endif
static void )"<<name<<R"(_dense_product(const double* a,const double* b,double* c) {
    // All three arrays are distinct and 64-byte aligned. The SIMD
    // dimension is the contiguous column index, never an integration point.
#if defined(__GNUC__) || defined(__clang__)
    a=static_cast<const double*>(__builtin_assume_aligned(a,64));
    b=static_cast<const double*>(__builtin_assume_aligned(b,64));
    c=static_cast<double*>(__builtin_assume_aligned(c,64));
#endif
    for (std::size_t i=0;i<Rows;++i) {
        auto* row=c+i*Cols;
        const std::size_t first=Upper?i:0;
        for (std::size_t j=first;j<Cols;++j) row[j]=a[i*Inner]*b[j];
        for (std::size_t k=1;k<Inner;++k) {
            const double x=a[i*Inner+k];
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC ivdep
#endif
            for (std::size_t j=first;j<Cols;++j) row[j]+=x*b[k*Cols+j];
        }
    }
}
)";
    if (fused) out<<R"(
template<std::size_t Rows, std::size_t Inner, std::size_t Cols,
         bool Add, bool Scale, bool Accumulate>
#if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#elif defined(_MSC_VER)
__declspec(noinline)
#endif
static void )"<<name<<R"(_dense_output(const double* a,const double* b,
                          const double* extra,double scale,double* out) {
    for (std::size_t i=0;i<Rows;++i) {
        alignas(64) double row[Cols];
        for (std::size_t j=0;j<Cols;++j) row[j]=a[i*Inner]*b[j];
        for (std::size_t k=1;k<Inner;++k) {
            const double x=a[i*Inner+k];
            for (std::size_t j=0;j<Cols;++j) row[j]+=x*b[k*Cols+j];
        }
        // Only a row of the dense product exists at any time. The final
        // scalar factor and optional addition are evaluated in output order.
        for (std::size_t j=0;j<Cols;++j) {
            double value=row[j];
            if constexpr (Add) value+=extra[i*Cols+j];
            if constexpr (Scale) value*=scale;
            if constexpr (Accumulate) out[i*Cols+j]+=value;
            else out[i*Cols+j]=value;
        }
    }
}
)";
    out<<(external?"void ":"static void ")<<name<<"(";
    for (Index i=0;i<p.inputs;++i) out<<(i?", ":"")<<"const double* in"<<i;
    for (Index i=0;i<p.outputs.size();++i) out<<(p.inputs||i?", ":"")<<"double* out"<<i;
    out<<") {\n";
    out<<std::setprecision(std::numeric_limits<double>::max_digits10)<<std::showpoint;
    std::vector<bool> emitted_matrices(p.graph.matrices().size());
    for (Index i:scalar_schedule(p,scheduled)) if (used[i]) {
        const auto& n=nodes[i];
        ++stats.nodes;
        if (n.op==Op::matrix_entry && !emitted_matrices[n.a]) {
            const auto& m=p.graph.matrices()[n.a];
            const auto prefix="m"+std::to_string(n.a);
            const auto array=[&](const std::string& name,const std::vector<Index>& values) {
                out<<"    alignas(64) const double "<<name<<"[] = {";
                for (Index j=0;j<values.size();++j) out<<(j?", ":"")<<v(values[j]);
                out<<"};\n";
            };
            array(prefix+"a",m.left);
            array(prefix+"b",m.right);
            out<<"    alignas(64) double "<<prefix<<"["<<m.rows*m.cols<<"];\n"
               <<"    "<<name<<"_dense_product<"<<m.rows<<", "<<m.inner<<", "<<m.cols<<", "<<(m.upper_triangle?"true":"false")<<">("
               <<prefix<<"a, "<<prefix<<"b, "<<prefix<<");\n";
            emitted_matrices[n.a]=true;
            ++stats.matrix_products;
            stats.triangular_products+=Index(m.upper_triangle);
            const Index entries=m.upper_triangle?m.rows*(m.rows+1)/2:m.rows*m.cols;
            stats.matrix_arithmetic+=entries*(2*m.inner-1);
        }
        out<<"    const double "<<v(i)<<" = ";
        switch (n.op) {
        case Op::matrix_entry: out<<"m"<<n.a<<"["<<n.b<<"]";break;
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
        case Op::sinc2: case Op::cosc2:
            out<<"fem::tensor_expression::rodrigues_coefficient<"<<(n.op==Op::sinc2?"true":"false")
               <<", "<<n.b<<">("<<v(n.a)<<")";++stats.arithmetic;break;
        }
        out<<";\n";
    }
    if (fused) {
        const auto& m=p.graph.matrices()[epilogue.matrix];
        Index rows=m.rows,cols=m.cols;
        auto left=m.left,right=m.right;
        if (epilogue.transpose) {
            // (A B)^T = B^T A^T: write the destination in contiguous order
            // without materializing either product or a result transpose.
            rows=m.cols;cols=m.rows;
            left.resize(rows*m.inner);right.resize(m.inner*cols);
            for (Index i=0;i<rows;++i) for (Index j=0;j<m.inner;++j)
                left[i*m.inner+j]=m.right[j*m.cols+i];
            for (Index i=0;i<m.inner;++i) for (Index j=0;j<cols;++j)
                right[i*cols+j]=m.left[j*m.inner+i];
        }
        const auto array=[&](const std::string& label,const std::vector<Index>& values) {
            out<<"    alignas(64) const double "<<label<<"[] = {";
            for (Index j=0;j<values.size();++j)
                out<<(j?", ":"")<<(values[j]==invalid_node?"0.0":v(values[j]));
            out<<"};\n";
        };
        array("final_a",left);
        array("final_b",right);
        const bool add=std::any_of(epilogue.extra.begin(),epilogue.extra.end(),
                                   [](Index i) { return i!=invalid_node; });
        const bool scale=epilogue.scale!=invalid_node;
        if (add) array("final_extra",epilogue.extra);
        out<<"    "<<name<<"_dense_output<"<<rows<<", "<<m.inner<<", "<<cols
           <<", "<<(add?"true":"false")<<", "<<(scale?"true":"false")
           <<", "<<(accumulate?"true":"false")<<">(final_a, final_b, "
           <<(add?"final_extra":"nullptr")<<", "<<(scale?v(epilogue.scale):"1.0")<<", out0);\n";
        ++stats.matrix_products;
        ++stats.fused_epilogues;
        stats.matrix_arithmetic+=rows*cols*(2*m.inner-1);
        stats.epilogue_arithmetic+=rows*cols*(Index(add)+Index(scale));
        stats.stores+=rows*cols;
    } else for (Index i=0;i<p.outputs.size();++i) for (Index j=0;j<p.outputs[i].size();++j) {
        if (i==symmetric_output && j%symmetric_size<j/symmetric_size) continue;
        out<<"    out"<<i<<"["<<j<<"] "<<(accumulate?"+=":"=")<<" "<<v(p.outputs[i][j])<<";\n";
        ++stats.stores;
    }
    out<<"}\n";
    return stats;
}
} // namespace fem::tensor_expression::detail
