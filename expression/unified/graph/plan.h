#pragma once
#include "operations.h"
#include "contraction.h"

namespace fem::tensor_expression::detail {

struct Plan {
    GraphData graph;
    std::array<NodeId,max_outputs> outputs{};
    std::array<NodeId,max_nodes> order{};
    std::array<Index,max_nodes> offset{};
    Index output_count=0,count=0,storage_size=0;
};

// Topological node order and dense logical component offsets. These offsets
// describe tensor shapes, not physical numerical storage.
template<class Definition>
consteval Plan make_plan() {
    Graph builder;
    const auto outputs=Definition{}(builder);
    static_assert(outputs.size()<=max_outputs);

    Plan plan;
    plan.graph=builder.data();
    plan.output_count=outputs.size();
    std::array<bool,max_nodes> live{};
    for (Index i=0;i<outputs.size();++i) {
        plan.outputs[i]=outputs[i];
        live[outputs[i]]=true;
    }
    for (Index i=0;i<plan.graph.input_count;++i) live[plan.graph.inputs[i]]=true;
    for (NodeId id=plan.graph.node_count;id-- > 0;) {
        if (!live[id]) continue;
        for (Index i=0;i<plan.graph.nodes[id].child_count;++i)
            live[plan.graph.child(id,i)]=true;
    }
    for (NodeId id=0;id<plan.graph.node_count;++id) {
        if (!live[id]) continue;
        plan.offset[id]=plan.storage_size;
        plan.storage_size+=plan.graph.nodes[id].shape.size();
        plan.order[plan.count++]=id;
    }
    return plan;
}

constexpr Index term_capacity(const Plan& plan) {
    Index count=0;
    for (Index i=0;i<plan.count;++i) {
        const auto& n=plan.graph.nodes[plan.order[i]];
        count+=n.shape.size()*contraction_width(n);
    }
    return count;
}

constexpr Index max_terms_per_entry(const Plan& plan) {
    Index count=1;
    for (Index i=0;i<plan.count;++i)
        count=std::max(count,contraction_width(plan.graph.nodes[plan.order[i]]));
    return count;
}

constexpr Index max_tensor_size(const Plan& plan) {
    Index count=1;
    for (Index i=0;i<plan.count;++i)
        count=std::max(count,plan.graph.nodes[plan.order[i]].shape.size());
    return count;
}

} // namespace fem::tensor_expression::detail
