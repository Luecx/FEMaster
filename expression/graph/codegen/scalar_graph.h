#pragma once
#include "../sparse/make_sparse_plan.h"
#include "scalar_node.h"
#include "matrix_product.h"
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
    using Op=ScalarOp;
    using Node=ScalarNode;
    using MatrixProduct=detail::MatrixProduct;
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

} // namespace fem::tensor_expression::detail
