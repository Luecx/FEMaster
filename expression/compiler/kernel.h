#pragma once
#include "../nodes/derivative.h"
#include "../tensor/tensor.h"
#include <tuple>
#include <utility>
#include <cstdint>
#include <stdexcept>

namespace fem::expression {
template<class... V> struct Inputs {};
template<class... E> struct Outputs {};
template<Expr... V> constexpr auto inputs(V...){return Inputs<V...>{};}
template<Expr... E> constexpr auto outputs(E...){return Outputs<E...>{};}
namespace detail {
template<Index N> struct Program {
    std::array<Node,Graph::capacity> nodes{};
    std::array<Id,N> roots{};
    std::array<Id,Graph::max_variables> base{},extent{};
    Id count{},input_count{};
};
struct Step { Op op{}; Id dst{}, a{}, b{}; double value{}; };
template<Index N> struct Schedule {
    std::array<Step,Graph::capacity> steps{};
    std::array<Id,N> gather{},destination{};
    Index count{},workspace_size{},gather_count{};
    std::uint64_t required{};
};
template<Index N,Index M> struct CompactSchedule {
    std::array<Step,N> steps{};
    std::array<Id,M> gather{},destination{};
    static constexpr Index count=N, gather_count=M;
    Index workspace_size{};
    std::uint64_t required{};
};
template<Index N> struct OutputLayout {
    std::array<Id,N> map{};
    std::array<double,N> constants{};
    std::array<bool,N> nonzero{};
    Index count{};
};
template<class T,class... Ts> consteval Index type_index() {
    static_assert((Index{0}+...+Index(std::same_as<T,Ts>))==1,"type must occur exactly once");
    constexpr std::array<bool,sizeof...(Ts)> matches{std::same_as<T,Ts>...};
    for(Index i=0;i<matches.size();++i) if(matches[i])return i;
    return 0;
}
}

template<class I,class O> class Kernel;
template<class... V,class... E> class alignas(64) Kernel<Inputs<V...>,Outputs<E...>> {
    static_assert(sizeof...(V)>0 && sizeof...(E)>0);
    static_assert((requires { V::id; } && ...),"inputs must be variables");
    using Id=detail::Id; using Op=detail::Op; using Graph=detail::Graph;
    using OutputTuple=std::tuple<E...>;
    static constexpr Index output_count=sizeof...(E), output_size=(E::size+...+Index{0});
    static constexpr Index input_size=(V::size+...+Index{0});
    static constexpr auto offsets=[] {
        std::array<Index,output_count> r{}; Index n=0,i=0;
        ((r[i++]=n,n+=E::size),...);return r;
    }();
    static consteval auto build() {
        constexpr std::array<Index,sizeof...(V)> ids{V::id...};
        for(Index i=0;i<ids.size();++i)for(Index j=0;j<i;++j)if(ids[i]==ids[j])throw "duplicate variable ID";
        Graph g;
        ((void)V::lower(g),...);
        detail::Program<output_size> p;
        Index offset=0;
        auto append=[&](auto r){for(auto x:r)p.roots[offset++]=x;};
        (append(E::lower(g)),...);
        if(g.input_count!=input_size)throw "unregistered variable in expression";
        p.nodes=g.nodes;p.count=g.count;p.base=g.base;p.extent=g.extent;p.input_count=g.input_count;
        return p;
    }
    static constexpr auto program=build();
    static consteval auto input_dependencies() {
        std::array<std::uint64_t,Graph::capacity> deps{};
        for(Id i=0;i<program.count;++i){auto n=program.nodes[i];
            switch(n.op){
                case Op::constant:break;
                case Op::input:for(Index j=0;j<Graph::max_variables;++j)if(program.base[j]!=detail::none && n.a>=program.base[j] && n.a-program.base[j]<program.extent[j])deps[i]=std::uint64_t{1}<<j;break;
                default:deps[i]=deps[n.a]|deps[n.b];break;
            }
        }
        std::array<std::uint64_t,output_count> out{};
        for(Index i=0;i<output_count;++i)for(Index j=offsets[i];j<(i+1==output_count?output_size:offsets[i+1]);++j)out[i]|=deps[program.roots[j]];
        return out;
    }
    static constexpr auto dependencies=input_dependencies();
    // Per-output compact representation: no storage for constants; one slot for identical roots.
    static consteval auto make_output_layout() {
        detail::OutputLayout<output_size> r;
        r.map.fill(detail::none);
        std::array<Id,Graph::capacity> seen{};
        seen.fill(detail::none);
        for(Index o=0;o<output_count;++o) {
            Index end=o+1==output_count?output_size:offsets[o+1];
            for(Index j=offsets[o];j<end;++j) {
                auto id=program.roots[j]; auto n=program.nodes[id];
                r.nonzero[j]=id!=0;
                if(n.op==Op::constant){r.constants[j]=n.value;continue;}
                if(seen[id]==detail::none)seen[id]=r.count++;
                r.map[j]=seen[id];
            }
            for(Index j=offsets[o];j<end;++j)seen[program.roots[j]]=detail::none;
        }
        return r;
    }
    static constexpr auto layout=make_output_layout();
    template<Index... OI> static consteval auto make_plan() {
        static_assert(sizeof...(OI)>0 && ((OI<output_count)&&...));
        constexpr Index root_count=(std::tuple_element_t<OI,OutputTuple>::size+...+Index{0});
        detail::Schedule<root_count> p;
        std::array<Id,root_count> roots{};
        std::array<Id,Graph::capacity> last{}, slots{}, free{};
        std::array<bool,Graph::capacity> live{};
        last.fill(detail::none);
        Index k=0;
        std::array<bool,output_size> selected{};
        auto select=[&](Index o,Index n){p.required|=dependencies[o];for(Index j=0;j<n;++j){
            auto component=offsets[o]+j; auto dst=layout.map[component];
            if(dst==detail::none||selected[dst])continue;
            selected[dst]=true;auto id=program.roots[component];roots[k]=id;p.destination[k++]=dst;live[id]=true;last[id]=program.count;
        }};
        (select(OI,std::tuple_element_t<OI,OutputTuple>::size),...);
        for(Id i=program.count;i-->0;)if(live[i]){
            auto n=program.nodes[i];
            if(n.op==Op::constant||n.op==Op::input)continue;
            for(Id j:{n.a,n.b}){live[j]=true;if(last[j]==detail::none)last[j]=i;}
        }
        Id next=0, nf=0;
        for(Id i=0;i<program.count;++i)if(live[i]){
            auto n=program.nodes[i]; Id dst=nf?free[--nf]:next++;slots[i]=dst;
            detail::Step s{n.op,dst,n.a,n.b,n.value};
            if(n.op!=Op::constant && n.op!=Op::input){
                s.a=slots[n.a];s.b=slots[n.b];
                // Release after operation, never alias an active operand and destination.
                if(last[n.a]==i)free[nf++]=s.a;
                if(n.b!=n.a && last[n.b]==i)free[nf++]=s.b;
            }
            p.steps[p.count++]=s;
        }
        for(Index i=0;i<k;++i)p.gather[i]=slots[roots[i]];
        p.gather_count=k;p.workspace_size=next;return p;
    }
    template<Index... OI> struct Plan {
        static constexpr auto raw=make_plan<OI...>();
        static constexpr auto value=[] {
            detail::CompactSchedule<raw.count,raw.gather_count> r;
            for(Index i=0;i<raw.count;++i)r.steps[i]=raw.steps[i];
            for(Index i=0;i<raw.gather_count;++i){r.gather[i]=raw.gather[i];r.destination[i]=raw.destination[i];}
            r.required=raw.required;r.workspace_size=raw.workspace_size;return r;
        }();
        // Separate arrays: runtime code need not retain the compile-time step table.
        static constexpr auto gather=value.gather;
        static constexpr auto destination=value.destination;
    };
    template<class Seq> struct AllPlan;
    template<Index... OI> struct AllPlan<std::index_sequence<OI...>> {using type=Plan<OI...>;};
    using FullPlan=typename AllPlan<std::make_index_sequence<output_count>>::type;
    std::array<double,input_size> input_{};
    std::array<double,layout.count> output_{};
    std::array<double,FullPlan::value.workspace_size> work_{};
    std::array<bool,output_count> valid_{};
    std::uint64_t bound_{};

    template<class P,Index I> inline void step(){
        constexpr auto s=P::value.steps[I];
        if constexpr(s.op==Op::constant)work_[s.dst]=s.value;
        else if constexpr(s.op==Op::input)work_[s.dst]=input_[s.a];
        else if constexpr(s.op==Op::add)work_[s.dst]=work_[s.a]+work_[s.b];
        else if constexpr(s.op==Op::sub)work_[s.dst]=work_[s.a]-work_[s.b];
        else if constexpr(s.op==Op::mul)work_[s.dst]=work_[s.a]*work_[s.b];
        else if constexpr(s.op==Op::div)work_[s.dst]=work_[s.a]/work_[s.b];
    }
    static constexpr Index chunk=64;
    template<class P,Index Start,Index... J> inline void run_chunk(std::index_sequence<J...>){(step<P,Start+J>(),...);}
    template<class P,Index... C> void run(std::index_sequence<C...>){
        (run_chunk<P,C*chunk>(std::make_index_sequence<((P::value.count-C*chunk)<chunk?(P::value.count-C*chunk):chunk)>{}),...);
    }
    template<Index... I> void evaluate_all(std::index_sequence<I...>){evaluate<I...>();}
public:
    static constexpr Index graph_nodes=program.count;
    static constexpr Index workspace_size=FullPlan::value.workspace_size;
    static constexpr Index full_steps=FullPlan::value.count;
    template<Index... OI> static constexpr Index steps=Plan<OI...>::value.count;
    template<Index... OI> static constexpr Index scratch_size=Plan<OI...>::value.workspace_size;
    static constexpr Index stored_output_components=layout.count;
    template<Index I> static constexpr auto sparsity=[] {
        static_assert(I<output_count);
        std::array<bool,std::tuple_element_t<I,OutputTuple>::size> r{};
        for(Index j=0;j<r.size();++j)r[j]=layout.nonzero[offsets[I]+j];return r;
    }();
    template<Index I> static constexpr Index unique_components=[] {
        static_assert(I<output_count);
        std::array<bool,Graph::capacity> seen{};Index n=0;
        for(Index j=offsets[I];j<offsets[I]+std::tuple_element_t<I,OutputTuple>::size;++j){auto r=program.roots[j];if(r!=0&&!seen[r]){seen[r]=true;++n;}}
        return n;
    }();
    template<class T,class S> void bind(T,const Tensor<S>& value){
        static_assert((std::same_as<T,V>||...));static_assert(std::same_as<typename T::shape,S>);
        constexpr auto start=program.base[T::id];constexpr auto bit=std::uint64_t{1}<<T::id;
        for(Index i=0;i<T::size;++i)input_[start+i]=value[i];
        bound_|=bit;for(Index i=0;i<output_count;++i)if(dependencies[i]&bit)valid_[i]=false;
    }
    template<Index... OI> requires(sizeof...(OI)>0) void evaluate(){
        using P=Plan<OI...>;constexpr auto& p=P::value;
        static_assert(p.workspace_size<=workspace_size);
        if((valid_[OI]&&...))return;
        if((bound_&p.required)!=p.required)throw std::logic_error("unbound expression input");
        run<P>(std::make_index_sequence<(p.count+chunk-1)/chunk>{});
        for(Index i=0;i<P::gather.size();++i)output_[P::destination[i]]=work_[P::gather[i]];
        ((valid_[OI]=true),...);
    }
    void evaluate(){evaluate_all(std::make_index_sequence<output_count>{});}
    template<Expr... R> requires(sizeof...(R)>0) void evaluate(R...){evaluate<detail::type_index<R,E...>()...>();}
    template<Index I> auto get() const {
        static_assert(I<output_count);if(!valid_[I])throw std::logic_error("output not evaluated or invalidated");
        Tensor<typename std::tuple_element_t<I,OutputTuple>::shape> r;
        // Compact maps are static, not per-instance; reconstruct dense public tensor.
        for(Index j=0;j<std::tuple_element_t<I,OutputTuple>::size;++j){auto k=offsets[I]+j;auto slot=layout.map[k];r[j]=slot==detail::none?layout.constants[k]:output_[slot];}return r;
    }
    template<Expr R> auto get(R) const {return get<detail::type_index<R,E...>()>();}
};
template<class... V,class... E> constexpr auto compile(Inputs<V...>,Outputs<E...>){return Kernel<Inputs<V...>,Outputs<E...>>{};}
}
