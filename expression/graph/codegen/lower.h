#pragma once
#include "../sparse/make_sparse_plan.h"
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
            if (std::holds_alternative<Inverse>(node.op) || std::holds_alternative<Determinant>(node.op)) {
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
                if (std::holds_alternative<Determinant>(node.op)) slots[out]=det;
                else {
                    const auto inv=g.div(g.constant(1.),det);
                    for (Index j=0;j<9;++j) slots[out+j]=g.mul(c[(j%3)*3+j/3],inv);
                }
            } else {
                const auto a=component(in,0);
                node.visit([&](const auto& operation) {
                    using T = std::decay_t<decltype(operation)>;
                    if constexpr (std::is_same_v<T, Reciprocal>) slots[out]=g.div(g.constant(1.),a);
                    else if constexpr (std::is_same_v<T, Sin>) slots[out]=g.make(Op::sin,a);
                    else if constexpr (std::is_same_v<T, Cos>) slots[out]=g.make(Op::cos,a);
                    else if constexpr (std::is_same_v<T, Exp>) slots[out]=g.make(Op::exp,a);
                    else if constexpr (std::is_same_v<T, Sqrt>) slots[out]=g.make(Op::sqrt,a);
                    else if constexpr (std::is_same_v<T, Sinc2>) slots[out]=g.make(Op::sinc2,a,operation.order);
                    else if constexpr (std::is_same_v<T, Cosc2>) slots[out]=g.make(Op::cosc2,a,operation.order);
                    else throw std::logic_error("scalar source lowering: unsupported primitive");
                });
            }
        }
        // A dense primal product is cheaper to execute as a small matrix
        // kernel than as hundreds of individually scheduled scalar sums.
        // Match every demanded sparse recipe before replacing it. The dense
        // full and upper-triangular cases are supported; structural zeros,
        // merged products, scales and other partial demands fall back.
        const auto* product_op = std::get_if<Matmul>(&node.op);
        if (hybrid && product_op && product_op->axes.rank==0 &&
            product_op->left.rank==2 && product_op->right.rank==2) {
            const Index rows=product_op->left.dims[0],inner=product_op->left.dims[1],cols=product_op->right.dims[1];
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
        for (Index j=0;j<layout.recipe_count;++j) {
            const auto r=sparse.recipes[layout.first_recipe+j];
            auto sum=term(r.first_term);
            if (r.constant!=0.) sum=g.add(g.constant(r.constant),sum);
            for (Index k=1;k<r.term_count;++k) sum=g.add(sum,term(r.first_term+k));
            slots[r.destination]=sum;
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

// Large graphs need not consume a C++ constexpr evaluation budget. This is
// used only by the offline generator, never by the numerical kernel.
template<class Definition>
ScalarProgram lower_scalar_offline(Definition definition, bool hybrid=false) {
    auto plan=make_plan_offline(definition);
    auto builder=std::make_unique<SparseBuilder<0,0,64,0>>(*plan);
    auto sparse=builder->build_and_prune();
    return lower_scalar_plan(*plan,sparse,hybrid);
}

} // namespace fem::tensor_expression::detail
