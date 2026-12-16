#pragma once
#include "pullback.h"
#include "../nodes/rotation.h"
#include <tuple>
#include <utility>
namespace fem::expression {
// Generic node-wise field expressions. These are tensor-level graph nodes;
// lowering builds the local block Jacobian/Hessian in the common compiler.
// A rotation provider owns the primitive R, dR, d²R for each node.
template<int Offset> struct TranslationField {
    static constexpr int offset=Offset;
    template<class Context> auto value(const Context& c,int n)const{
        return c.position(n);
    }
    template<class Map,class Context> void lower(Map& map,int i,const Context& c,int n)const{
        map.identity(i,c.dof(n,offset),value(c,n));
    }
};
template<int Offset,class V> struct RotationField {
    V reference;
    template<class Map,class Context> void lower(Map& map,int i,const Context& c,int n)const{
        map.nonlinear(i,c.dof(n,Offset),RotatedVector(c.rotation(n),reference(n)));
    }
};
template<int Offset=0> constexpr auto position_field(){return TranslationField<Offset>{};}
template<int Offset=3,class V> auto rotate_field(V v){return RotationField<Offset,V>{std::move(v)};}
template<class... Fields> struct FieldGraph {std::tuple<Fields...> fields;};
template<class... Fields> auto concatenate_fields(Fields... f){return FieldGraph<Fields...>{{std::move(f)...}};}
template<int Nodes,int Q,class... Fields> class MappedKernel {
    static constexpr int count=sizeof...(Fields);
    BlockPullback<Nodes*count,Q> map;
    template<class Context,std::size_t... I> void bind_impl(const FieldGraph<Fields...>& graph,const Context& c,std::index_sequence<I...>){
        auto field=[&]<std::size_t J>(){
            for(int n=0;n<Nodes;++n)std::get<J>(graph.fields).lower(map,J*Nodes+n,c,n);
        };
        (field.template operator()<I>(),...);
    }
public:
    template<class Context> MappedKernel(const FieldGraph<Fields...>& graph,const Context& c){
        bind_impl(graph,c,std::index_sequence_for<Fields...>{});
    }
    const auto& values()const{return map.y;}
    struct First {double value;typename BlockPullback<Nodes*count,Q>::Gradient gradient;};
    template<class H> First evaluate(const H& h)const{
        const typename BlockPullback<Nodes*count,Q>::Values g=h*map.y;
        return {0.5*(map.y.array()*g.array()).sum(),map.gradient(g)};
    }
    template<class H> auto gradient(const H& h)const{return evaluate(h).gradient;}
    template<class H> double value(const H& h)const{return evaluate(h).value;}
    // Explicit mathematical structure, not an element-specific derivative.
    template<class H,class K> void add_symmetric_hessian(const H& h,K& k,double scale=1.0)const{
        map.add_symmetric_hessian(h,h*map.y,k,scale);
    }
    template<class H,class K> void add_squared_energy(const H& h,K& k,typename BlockPullback<Nodes*count,Q>::Gradient& f,double weight)const{
        const typename BlockPullback<Nodes*count,Q>::Values g=h*map.y;
        const double v=0.5*(map.y.array()*g.array()).sum();
        const auto j=map.gradient(g);
        f.noalias()+=weight*v*j;
        k.noalias()+=weight*j*j.transpose();
        map.add_symmetric_hessian(h,g,k,weight*v);
    }
    template<class H,class K> void add_hessian(const H& h,K& k,double scale=1.0)const{
        map.add_hessian(h,h*map.y,k,scale);
    }
};
template<int Nodes,int Q,class Context,class... Fields>
auto compile(const FieldGraph<Fields...>& graph,const Context& c){
    return MappedKernel<Nodes,Q,Fields...>(graph,c);
}
}
