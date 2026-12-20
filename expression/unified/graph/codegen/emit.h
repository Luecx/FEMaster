#pragma once
#include "../sparsity.h"
#include <bit>
#include <iomanip>
#include <limits>
#include <map>
#include <memory>
#include <ostream>
#include <string>
#include <tuple>
#include <vector>
#include "source_stats.h"
#include "schedule.h"
#include "find_matrix_epilogue.h"

namespace fem::tensor_expression::detail {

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
