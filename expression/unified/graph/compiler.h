#pragma once
#include "operations.h"
#include "kernels.h"
#include "../core/tensor.h"
#include <algorithm>
#include <stdexcept>
#include <type_traits>

namespace fem::tensor_expression {

namespace detail {

struct Plan {
    GraphData graph;
    std::array<NodeId,max_outputs> outputs{};
    std::array<NodeId,max_nodes> order{};
    std::array<Index,max_nodes> offset{};
    Index output_count = 0, count = 0, storage_size = 0;
};

// All nodes already appear in dependency order. Remove dead nodes and assign
// each live node a contiguous owned tensor slot. External workspaces are not used.
template<class Definition>
consteval Plan make_plan() {
    Graph builder;
    const auto outputs = Definition{}(builder);
    static_assert(outputs.size() <= max_outputs);

    Plan plan;
    plan.graph = builder.data();
    plan.output_count = outputs.size();
    std::array<bool,max_nodes> live{};
    for (Index i = 0; i < outputs.size(); ++i) {
        plan.outputs[i] = outputs[i];
        live[outputs[i]] = true;
    }
    for (Index i = 0; i < plan.graph.input_count; ++i) live[plan.graph.inputs[i]] = true;
    for (Index id = plan.graph.node_count; id-- > 0;) {
        if (!live[id]) continue;
        for (Index i = 0; i < plan.graph.nodes[id].child_count; ++i)
            live[plan.graph.child(id,i)] = true;
    }
    for (NodeId id = 0; id < plan.graph.node_count; ++id) {
        if (!live[id]) continue;
        plan.offset[id] = plan.storage_size;
        plan.storage_size += plan.graph.nodes[id].shape.size();
        plan.order[plan.count++] = id;
    }
    return plan;
}

} // namespace detail

template<class Definition>
class Kernel {
    static constexpr auto plan = detail::make_plan<Definition>();
    std::array<double,plan.storage_size> storage_{};
    std::array<bool,plan.graph.input_count> bound_{};
    bool valid_ = false;

    template<NodeId Id>
    double* value() { return storage_.data()+plan.offset[Id]; }

    template<NodeId Id>
    const double* value() const { return storage_.data()+plan.offset[Id]; }

    template<NodeId Id, Index I>
    const double* child() const { return value<plan.graph.child(Id,I)>(); }

    template<NodeId Id, Index... I>
    void evaluate_join(double* out, std::index_sequence<I...>) {
        constexpr auto n = plan.graph.nodes[Id];
        if constexpr (n.op == Operation::stack) {
            Index offset = 0;
            const auto copy = [&](const double* src, Index count) {
                std::copy_n(src,count,out+offset);
                offset += count;
            };
            (copy(child<Id,I>(),plan.graph.nodes[plan.graph.child(Id,I)].shape.size()),...);
        } else {
            constexpr Index inner = [=] {
                Index count = 1;
                for (Index i = n.p+1; i < n.shape.rank; ++i) count *= n.shape.dims[i];
                return count;
            }();
            constexpr Index row_size = n.shape.dims[n.p]*inner;
            for (Index row = 0; row < n.shape.size()/row_size; ++row) {
                Index offset = row*row_size;
                const auto copy = [&](const double* src, Index count) {
                    std::copy_n(src+row*count,count,out+offset);
                    offset += count;
                };
                (copy(child<Id,I>(),plan.graph.nodes[plan.graph.child(Id,I)].shape.dims[n.p]*inner),...);
            }
        }
    }

    // One instantiation per live node, with statically known operation and
    // dimensions. No runtime opcode dispatch and no recursive expression types.
    template<NodeId Id>
    void evaluate_node() {
        constexpr auto n = plan.graph.nodes[Id];
        constexpr auto op = n.op;
        constexpr Index size = n.shape.size();
        if constexpr (op == Operation::variable) {
            return;
        } else {
            double* out = value<Id>();
            if constexpr (op == Operation::zero || op == Operation::constant) {
                std::fill_n(out,size,n.value);
            } else if constexpr (op == Operation::identity || op == Operation::unit_derivative) {
                constexpr Index width = op == Operation::identity ? n.shape.dims[0] : n.p;
                for (Index i = 0; i < width; ++i)
                    for (Index j = 0; j < width; ++j) out[i*width+j] = double(i == j);
            } else if constexpr (op == Operation::add) {
                const auto a = child<Id,0>(), b = child<Id,1>();
                for (Index i = 0; i < size; ++i) out[i] = a[i]+b[i];
            } else if constexpr (op == Operation::negate) {
                const auto a = child<Id,0>();
                for (Index i = 0; i < size; ++i) out[i] = -a[i];
            } else if constexpr (is_bilinear(op)) {
                detail::evaluate_bilinear<n>(child<Id,0>(),child<Id,1>(),out);
            } else if constexpr (op == Operation::reshape || op == Operation::slice) {
                std::copy_n(child<Id,0>()+n.p,size,out);
            } else if constexpr (op == Operation::swap_axes) {
                const auto a = child<Id,0>();
                constexpr auto in = plan.graph.nodes[plan.graph.child(Id,0)].shape;
                for (Index i = 0; i < size; ++i) {
                    Index remaining = i;
                    std::array<Index,n.shape.rank> coordinates{};
                    for (Index j = n.shape.rank; j-- > 0;) {
                        coordinates[j] = remaining%n.shape.dims[j];
                        remaining /= n.shape.dims[j];
                    }
                    std::swap(coordinates[n.p],coordinates[n.q]);
                    Index source = 0;
                    for (Index j = 0; j < in.rank; ++j) source = source*in.dims[j]+coordinates[j];
                    out[i] = a[source];
                }
            } else if constexpr (op == Operation::diagonal || op == Operation::symmetric) {
                const auto a = child<Id,0>();
                constexpr Index width = n.p, stride = size/(width*width);
                for (Index i = 0; i < width; ++i)
                    for (Index j = 0; j < width; ++j)
                        for (Index k = 0; k < stride; ++k) {
                            if constexpr (op == Operation::diagonal)
                                out[(i*width+j)*stride+k] = i == j ? a[i*stride+k] : 0.;
                            else
                                out[(i*width+j)*stride+k] = a[(std::min(i,j)*width+std::max(i,j))*stride+k];
                        }
            } else if constexpr (op == Operation::concatenate || op == Operation::stack) {
                evaluate_join<Id>(out,std::make_index_sequence<n.child_count>{});
            } else if constexpr (op == Operation::inverse || op == Operation::determinant) {
                const auto a = child<Id,0>();
                const auto c = detail::cofactors(a);
                const double det = detail::determinant3(a,c);
                if constexpr (op == Operation::determinant) out[0] = det;
                else {
                    const double inv_det = 1./det;
                    for (Index i = 0; i < 3; ++i)
                        for (Index j = 0; j < 3; ++j) out[i*3+j] = c[j*3+i]*inv_det;
                }
            } else if constexpr (op == Operation::reciprocal) {
                out[0] = 1./child<Id,0>()[0];
            } else if constexpr (op == Operation::sin) {
                out[0] = std::sin(child<Id,0>()[0]);
            } else if constexpr (op == Operation::cos) {
                out[0] = std::cos(child<Id,0>()[0]);
            } else if constexpr (op == Operation::exp) {
                out[0] = std::exp(child<Id,0>()[0]);
            } else if constexpr (op == Operation::sqrt) {
                out[0] = std::sqrt(child<Id,0>()[0]);
            } else if constexpr (op == Operation::sinc2 || op == Operation::cosc2) {
                out[0] = rodrigues_coefficient<op == Operation::sinc2,n.p>(child<Id,0>()[0]);
            }
        }
    }

    template<Index... I>
    void evaluate_all(std::index_sequence<I...>) {
        (evaluate_node<plan.order[I]>(),...);
    }

public:
    static constexpr Index graph_nodes = plan.count;
    static constexpr Index graph_raw_nodes = plan.graph.node_count;
    static constexpr Index storage_bytes = plan.storage_size*sizeof(double);

    template<Index I, class S>
    void bind(const Tensor<S>& x) {
        static_assert(I < plan.graph.input_count);
        constexpr auto id = plan.graph.inputs[I];
        static_assert(dimensions<S>() == plan.graph.nodes[id].shape);
        std::copy_n(x.values.data(),S::size,value<id>());
        bound_[I] = true;
        valid_ = false;
    }

    void evaluate() {
        for (bool b : bound_) if (!b) throw std::logic_error("unbound tensor input");
        evaluate_all(std::make_index_sequence<plan.count>{});
        valid_ = true;
    }

    template<Index I>
    auto get() const {
        static_assert(I < plan.output_count);
        if (!valid_) throw std::logic_error("evaluate first");
        constexpr auto id = plan.outputs[I];
        using S = ShapeOf<plan.graph.nodes[id].shape>;
        Tensor<S> result;
        std::copy_n(value<id>(),S::size,result.values.data());
        return result;
    }
};

// The stateless definition is evaluated once at compile time. The resulting
// kernel owns all its numerical values, with no expression objects at runtime.
template<class Definition>
auto compile(Definition) {
    static_assert(std::is_empty_v<Definition>, "compile expects a stateless graph definition");
    return Kernel<Definition>{};
}

} // namespace fem::tensor_expression
