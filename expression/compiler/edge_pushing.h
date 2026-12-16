#pragma once
#include "../nodes/derivative.h"
#include <vector>
#include <map>
namespace fem::expression::detail {
// Sparse reverse vertex elimination on the scalar DAG. All edge weights
// are symbolic node IDs. This experimental pass runs outside constexpr.
template<Index N>
auto edge_pushing(Graph& g,Id root,const std::array<Id,N>& variables){
    const Id end=g.count;
    std::vector<bool> active(end,false);
    for(auto v:variables)active[v]=true;
    for(Id i=0;i<end;++i){
        const auto n=g.nodes[i];
        if(n.op!=Op::constant&&n.op!=Op::input)
            active[i]=active[n.a]||active[n.b];
    }
    std::vector<Id> adj(end,0);
    std::vector<std::map<Id,Id>> edges(end);
    adj[root]=1;
    auto accum=[&](Id i,Id j,Id v){
        if(!v||!active[i]||!active[j])return;
        auto& row=edges[i];const auto it=row.find(j);
        const auto x=g.add(it==row.end()?0:it->second,v);
        if(x){row[j]=x;if(i!=j)edges[j][i]=x;}
        else {row.erase(j);if(i!=j)edges[j].erase(i);}
    };
    for(Id i=end;i-->0;){
        if(!active[i])continue;
        const auto n=g.nodes[i];
        if(n.op==Op::input||n.op==Op::constant)continue;
        if(!adj[i]&&edges[i].empty())continue;
        const Id a=n.a,b=n.b;
        Id da=0,db=0,daa=0,dab=0,dbb=0;
        switch(n.op){
            case Op::add:da=db=1;break;
            case Op::sub:da=1;db=g.constant(-1);break;
            case Op::mul:da=b;db=a;dab=1;break;
            case Op::div:{
                const auto b2=g.mul(b,b);
                da=g.div(1,b);db=g.sub(0,g.div(a,b2));
                dab=g.sub(0,g.div(1,b2));
                dbb=g.div(g.mul(g.constant(2),a),g.mul(b2,b));
                break;
            }
            case Op::sinc2:case Op::cosc2:
                da=g.unary(static_cast<Op>(static_cast<unsigned>(n.op)+1),a);
                daa=g.unary(static_cast<Op>(static_cast<unsigned>(n.op)+2),a);
                break;
            case Op::sinc2_d1:case Op::cosc2_d1:
                if(adj[i])throw "edge pushing requires rotation derivative order > 2";
                da=g.unary(static_cast<Op>(static_cast<unsigned>(n.op)+1),a);
                break;
            case Op::sinc2_d2:case Op::cosc2_d2:
                throw "edge pushing requires rotation derivative order > 2";
            default:break;
        }
        // Merge repeated operands before applying the chain rule.
        if(a==b){
            da=g.add(da,db);
            daa=g.add(g.add(daa,dbb),g.mul(g.constant(2),dab));
            db=dab=dbb=0;
        }
        const std::array<Id,2> p{a,b},d{da,db};
        const auto row=std::move(edges[i]);
        edges[i].clear();
        // Remove the eliminated vertex and substitute its differential.
        for(auto [j,w]:row){
            if(j==i){
                for(Index u=0;u<2;++u)for(Index v=u;v<2;++v)
                    if(d[u]&&d[v]&&active[p[u]]&&active[p[v]])
                        accum(p[u],p[v],g.mul(w,g.mul(d[u],d[v])));
            }else{
                edges[j].erase(i);
                for(Index u=0;u<2;++u)if(d[u]&&active[p[u]]){
                    auto z=g.mul(w,d[u]);
                    if(p[u]==j)z=g.mul(g.constant(2),z);
                    accum(p[u],j,z);
                }
            }
        }
        const auto w=adj[i];
        if(w){
            if(da&&active[a])adj[a]=g.add(adj[a],g.mul(w,da));
            if(db&&active[b])adj[b]=g.add(adj[b],g.mul(w,db));
            if(daa&&active[a])accum(a,a,g.mul(w,daa));
            if(dab&&active[a]&&active[b])accum(a,b,g.mul(w,dab));
            if(dbb&&active[b])accum(b,b,g.mul(w,dbb));
        }
    }
    std::array<Id,N*N> r{};
    for(Index i=0;i<N;++i)for(Index j=0;j<N;++j){
        const auto it=edges[variables[i]].find(variables[j]);
        if(it!=edges[variables[i]].end())r[i*N+j]=it->second;
    }
    return r;
}
}
namespace fem::expression {
template<class F,class V> struct EdgeHessian : Expression<EdgeHessian<F,V>,Shape<V::size,V::size>> {
    static_assert(F::shape::rank==0);
    static auto lower(detail::Graph& g){
        const auto v=detail::lower<V>(g);
        const auto f=detail::lower<F>(g)[0];
        return detail::edge_pushing(g,f,v);
    }
};
template<Expr F,Index I,class S> auto edge_hessian(F,Variable<I,S>){return EdgeHessian<F,Variable<I,S>>{};}
}
