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
#include "matrix_epilogue.h"
#include "scalar_program.h"

namespace fem::tensor_expression::detail {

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

} // namespace fem::tensor_expression::detail
