#pragma once
#include "lower.h"
#include "source_stats.h"
#include "emit.h"
#include <sstream>

namespace fem::tensor_expression::detail {
// Large scalar source graphs are emitted as small straight-line functions.
// Only values crossing a block boundary occupy the temporary array. The
// generator assigns these slots from their lifetimes, not from tensor sizes.
// No tape is interpreted or differentiated at numerical runtime.
inline ScalarSourceStats emit_blocked_scalar_cpp(std::ostream& out,const ScalarProgram& p,
                                                  const std::string& name,Index block_size=512) {
    using Op=ScalarGraph::Op;
    if(!p.graph.matrices().empty()||!block_size)throw std::logic_error("blocked source expects scalar operations");
    const auto used=p.graph.live(p.outputs);
    const auto& nodes=p.graph.nodes();
    std::vector<Index> order,block(nodes.size(),invalid_node),last(nodes.size(),0),slot(nodes.size(),invalid_node);
    const auto primitive=[&](Index i){return nodes[i].op==Op::input||nodes[i].op==Op::constant;};
    for(Index i=0;i<nodes.size();++i) if(used[i]&&!primitive(i)){
        block[i]=order.size()/block_size;last[i]=block[i];order.push_back(i);
    }
    const Index blocks=(order.size()+block_size-1)/block_size;
    auto visit=[&](Index i,auto f) {
        const auto& n=nodes[i];
        f(n.a);
        if(n.op==Op::add||n.op==Op::multiply||n.op==Op::divide)f(n.b);
    };
    for(Index i:order)visit(i,[&](Index dep){if(!primitive(dep))last[dep]=std::max(last[dep],block[i]);});
    // Outputs are stored at the end of the wrapper.
    for(const auto& row:p.outputs)for(Index i:row)if(!primitive(i))last[i]=blocks;
    std::vector<std::vector<Index>> free_after(blocks+1);
    std::vector<Index> free_slots;
    Index slots=0,previous=invalid_node;
    for(Index i:order){
        const auto b=block[i];
        if(b!=previous){
            if(b)for(Index s:free_after[b-1])free_slots.push_back(s);
            previous=b;
        }
        if(last[i]>b){
            if(free_slots.empty())slot[i]=slots++;
            else {slot[i]=free_slots.back();free_slots.pop_back();}
            free_after[last[i]].push_back(slot[i]);
        }
    }
    auto literal=[](double value){std::ostringstream s;s<<std::setprecision(std::numeric_limits<double>::max_digits10)<<std::showpoint<<value;return s.str();};
    auto value=[&](Index i,Index b)->std::string {
        const auto& n=nodes[i];
        if(n.op==Op::input)return "in["+std::to_string(n.a)+"]["+std::to_string(n.b)+"]";
        if(n.op==Op::constant)return literal(n.value);
        if(block[i]==b)return "v"+std::to_string(i);
        if(slot[i]==invalid_node)throw std::logic_error("missing cross-block value");
        return "tmp["+std::to_string(slot[i])+"]";
    };
    ScalarSourceStats stats;
    for(Index b=0;b<blocks;++b) {
        out<<"\n#if defined(__GNUC__) || defined(__clang__)\n__attribute__((noinline))\n#elif defined(_MSC_VER)\n__declspec(noinline)\n#endif\n";
        out<<"static void "<<name<<"_block"<<b<<"(const double* const* in,double* tmp) {\n";
        for(Index j=b*block_size;j<std::min(order.size(),(b+1)*block_size);++j){
            const auto i=order[j];const auto& n=nodes[i];
            const auto a=value(n.a,b);
            out<<"    const double v"<<i<<" = ";
            switch(n.op) {
            case Op::add:out<<a<<" + "<<value(n.b,b);break;
            case Op::multiply:out<<a<<" * "<<value(n.b,b);break;
            case Op::divide:out<<a<<" / "<<value(n.b,b);break;
            case Op::negate:out<<"-"<<a;break;
            case Op::sin:out<<"std::sin("<<a<<")";break;
            case Op::cos:out<<"std::cos("<<a<<")";break;
            case Op::exp:out<<"std::exp("<<a<<")";break;
            case Op::sqrt:out<<"std::sqrt("<<a<<")";break;
            case Op::sinc2:case Op::cosc2:
                out<<"fem::tensor_expression::rodrigues_coefficient<"<<(n.op==Op::sinc2?"true":"false")<<", "<<n.b<<">("<<a<<")";break;
            default:throw std::logic_error("invalid blocked scalar operation");
            }
            out<<";\n";++stats.arithmetic;++stats.nodes;
            if(slot[i]!=invalid_node)out<<"    tmp["<<slot[i]<<"] = v"<<i<<";\n";
        }
        out<<"}\n";
    }
    out<<"void "<<name<<"(";
    for(Index i=0;i<p.inputs;++i)out<<(i?", ":"")<<"const double* in"<<i;
    for(Index i=0;i<p.outputs.size();++i)out<<(p.inputs||i?", ":"")<<"double* out"<<i;
    out<<") {\n    const double* in[] = {";
    for(Index i=0;i<p.inputs;++i)out<<(i?", ":"")<<"in"<<i;
    out<<"};\n    alignas(64) double tmp["<<std::max<Index>(1,slots)<<"];\n";
    for(Index b=0;b<blocks;++b)out<<"    "<<name<<"_block"<<b<<"(in,tmp);\n";
    for(Index i=0;i<p.outputs.size();++i)for(Index j=0;j<p.outputs[i].size();++j){
        out<<"    out"<<i<<"["<<j<<"] = "<<value(p.outputs[i][j],blocks)<<";\n";++stats.stores;
    }
    out<<"}\n";
    return stats;
}
}
