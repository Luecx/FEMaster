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
#include "scalar_program.h"

namespace fem::tensor_expression::detail {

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

} // namespace fem::tensor_expression::detail
