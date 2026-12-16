#pragma once
#include "kernel.h"
#include <chrono>
#include <ostream>
#include <memory>
namespace fem::expression {
template<class... V,class... E>
void inspect_graph(std::ostream& out,const char* name,unsigned rewrite,Inputs<V...>,Outputs<E...>){
    const auto start=std::chrono::steady_clock::now();
    try{
        // Heap allocation is only for the diagnostic compiler, never for FE evaluation.
        auto graph=std::make_unique<detail::Graph>();auto& g=*graph;g.rewrite=rewrite;
        ((void)detail::lower<V>(g),...);
        std::array<bool,detail::Graph::capacity> live{};
        auto mark=[&](auto roots){for(auto id:roots)live[id]=true;};
        (mark(detail::lower<E>(g)),...);
        Index nodes=0,arithmetic=0;
        for(detail::Id i=g.count;i-->0;)if(live[i]){
            ++nodes;const auto n=g.nodes[i];
            if(n.op!=detail::Op::constant&&n.op!=detail::Op::input){
                ++arithmetic;live[n.a]=true;live[n.b]=true;
            }
        }
        const auto ms=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
        out<<"graph "<<name<<" rewrite="<<rewrite<<" raw="<<g.count<<" live="<<nodes
           <<" arithmetic="<<arithmetic<<" dead="<<g.count-nodes
           <<" factor="<<g.factored<<" canonical="<<g.canonicalized<<" build_ms="<<ms<<"\n";
    }catch(const char* e){out<<"graph "<<name<<" rewrite="<<rewrite<<" unavailable: "<<e<<"\n";}
}
}
