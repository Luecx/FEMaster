#pragma once
#include "../nodes/derivative.h"
#include "../tensor/tensor.h"
#include <tuple>
#include <utility>
#include <cstdint>
#include <stdexcept>

#if defined(__GNUC__) || defined(__clang__)
#define FEM_EXPR_FORCE_INLINE inline __attribute__((always_inline))
#define FEM_EXPR_NOINLINE __attribute__((noinline))
#elif defined(_MSC_VER)
#define FEM_EXPR_FORCE_INLINE __forceinline
#define FEM_EXPR_NOINLINE __declspec(noinline)
#else
#define FEM_EXPR_FORCE_INLINE inline
#define FEM_EXPR_NOINLINE
#endif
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
    Index expression_count{},expression_hits{},factored{},canonicalized{},live_count{};
    unsigned rewrite{};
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

template<class I,class O,unsigned Optimize=0> class Kernel;
template<class... V,class... E,unsigned Optimize> class alignas(64) Kernel<Inputs<V...>,Outputs<E...>,Optimize> {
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
    static constexpr auto build_candidate(unsigned rewrite) {
        constexpr std::array<Index,sizeof...(V)> ids{V::id...};
        for(Index i=0;i<ids.size();++i)for(Index j=0;j<i;++j)if(ids[i]==ids[j])throw "duplicate variable ID";
        Graph g;g.rewrite=rewrite;
        ((void)detail::lower<V>(g),...);
        detail::Program<output_size> p;
        Index offset=0;
        auto append=[&](auto r){for(auto x:r)p.roots[offset++]=x;};
        (append(detail::lower<E>(g)),...);
        if(g.input_count!=input_size)throw "unregistered variable in expression";
        p.expression_count=g.expression_count;p.expression_hits=g.expression_hits;
        p.nodes=g.nodes;p.count=g.count;p.base=g.base;p.extent=g.extent;p.input_count=g.input_count;
        p.rewrite=rewrite;p.factored=g.factored;p.canonicalized=g.canonicalized;
        // Exact dead-code count over all declared outputs. No numerical work.
        std::array<bool,Graph::capacity> live{};
        for(auto id:p.roots)live[id]=true;
        for(Id i=p.count;i-->0;)if(live[i]){
            const auto n=p.nodes[i];++p.live_count;
            if(n.op!=Op::constant&&n.op!=Op::input){live[n.a]=true;live[n.b]=true;}
        }
        return p;
    }
    static consteval auto build(){
        auto base=build_candidate(0);
        if constexpr(Optimize!=0){
            auto candidate=build_candidate(Optimize);
            if(candidate.live_count<base.live_count)return candidate;
        }
        return base;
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
    template<bool Reuse,Index... OI> static consteval auto make_plan() {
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
            auto n=program.nodes[i]; Id dst=Reuse && nf?free[--nf]:next++;slots[i]=dst;
            detail::Step s{n.op,dst,n.a,n.b,n.value};
            if(n.op!=Op::constant && n.op!=Op::input){
                s.a=slots[n.a];s.b=slots[n.b];
                // Release after operation, never alias an active operand and destination.
                if constexpr(Reuse){if(last[n.a]==i)free[nf++]=s.a; if(n.b!=n.a && last[n.b]==i)free[nf++]=s.b;}
            }
            p.steps[p.count++]=s;
        }
        for(Index i=0;i<k;++i)p.gather[i]=slots[roots[i]];
        p.gather_count=k;p.workspace_size=next;return p;
    }
    template<bool Reuse,Index... OI> struct PlanImpl {
        static constexpr auto raw=make_plan<Reuse,OI...>();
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
    template<Index... OI> using Plan=PlanImpl<true,OI...>;
    template<bool Reuse,class Seq> struct AllPlan;
    template<bool Reuse,Index... OI> struct AllPlan<Reuse,std::index_sequence<OI...>> {using type=PlanImpl<Reuse,OI...>;};
    using FullPlan=typename AllPlan<true,std::make_index_sequence<output_count>>::type;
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
        else work_[s.dst]=detail::rotation_scalar(s.op,work_[s.a]);
    }
    static constexpr Index chunk=64;
    template<class P,Index Start,Index... J> inline void run_chunk(std::index_sequence<J...>){(step<P,Start+J>(),...);}
    template<class P,Index... C> void run(std::index_sequence<C...>){
        (run_chunk<P,C*chunk>(std::make_index_sequence<((P::value.count-C*chunk)<chunk?(P::value.count-C*chunk):chunk)>{}),...);
    }
    template<Index... I> void evaluate_all(std::index_sequence<I...>){evaluate<I...>();}
    template<class P> static consteval auto reciprocal_plan(){
        // All SSA destinations are unique; denominator slots therefore identify values.
        std::array<Index,P::value.workspace_size> counts{};
        std::array<Index,P::value.workspace_size> index{};
        index.fill(P::value.workspace_size);
        for(auto s:P::value.steps)if(s.op==Op::div)++counts[s.b];
        Index n=0;
        for(Index i=0;i<counts.size();++i)if(counts[i]>1)index[i]=n++;
        return std::pair{index,n};
    }
    template<class P> struct ReciprocalPlan {
        static constexpr auto plan=reciprocal_plan<P>();
        static constexpr auto first=[] {
            std::array<Index,plan.second> r{};
            r.fill(P::value.count);
            for(Index i=0;i<P::value.count;++i){
                auto s=P::value.steps[i];
                if(s.op==Op::div && plan.first[s.b]!=P::value.workspace_size){
                    auto j=plan.first[s.b];if(r[j]==P::value.count)r[j]=i;
                }
            }
            return r;
        }();
    };
    template<class P,Index I,class W,class R> FEM_EXPR_FORCE_INLINE void reciprocal_step(W& w,R& r){
        constexpr auto s=P::value.steps[I];
        if constexpr(s.op==Op::div){
            constexpr auto j=ReciprocalPlan<P>::plan.first[s.b];
            if constexpr(j!=P::value.workspace_size){
                if constexpr(ReciprocalPlan<P>::first[j]==I)r[j]=1.0/w[s.b];
                w[s.dst]=w[s.a]*r[j];
            }else w[s.dst]=w[s.a]/w[s.b];
        }else local_step<P,I>(w);
    }
    template<class P,Index Start,class W,class R,Index... J>
    FEM_EXPR_FORCE_INLINE void reciprocal_chunk(W& w,R& r,std::index_sequence<J...>){(reciprocal_step<P,Start+J>(w,r),...);}
    template<class P,class W,class R,Index... C>
    FEM_EXPR_FORCE_INLINE void reciprocal_run(W& w,R& r,std::index_sequence<C...>){
        (reciprocal_chunk<P,C*chunk>(w,r,std::make_index_sequence<((P::value.count-C*chunk)<chunk?(P::value.count-C*chunk):chunk)>{}),...);
    }
    template<class P,Index I,class W> FEM_EXPR_FORCE_INLINE void local_step(W& w){
        constexpr auto s=P::value.steps[I];
        if constexpr(s.op==Op::constant)w[s.dst]=s.value;
        else if constexpr(s.op==Op::input)w[s.dst]=input_[s.a];
        else if constexpr(s.op==Op::add)w[s.dst]=w[s.a]+w[s.b];
        else if constexpr(s.op==Op::sub)w[s.dst]=w[s.a]-w[s.b];
        else if constexpr(s.op==Op::mul)w[s.dst]=w[s.a]*w[s.b];
        else if constexpr(s.op==Op::div)w[s.dst]=w[s.a]/w[s.b];
        else w[s.dst]=detail::rotation_scalar(s.op,w[s.a]);
    }
    template<class P,Index Start,class W,Index... J>
    FEM_EXPR_FORCE_INLINE void local_chunk(W& w,std::index_sequence<J...>){(local_step<P,Start+J>(w),...);}
    template<class P,class W,Index... C>
    FEM_EXPR_FORCE_INLINE void local_run(W& w,std::index_sequence<C...>){
        (local_chunk<P,C*chunk>(w,std::make_index_sequence<((P::value.count-C*chunk)<chunk?(P::value.count-C*chunk):chunk)>{}),...);
    }
    template<class P,class W,Index... J>
    FEM_EXPR_FORCE_INLINE void local_gather(const W& w,std::index_sequence<J...>){
        ((output_[P::destination[J]]=w[P::gather[J]]),...);
    }
    template<bool Reuse,Index... OI> void evaluate_local_impl(std::index_sequence<OI...>){
        using P=PlanImpl<Reuse,OI...>; constexpr auto& p=P::value;
        if((valid_[OI]&&...))return;
        if((bound_&p.required)!=p.required)throw std::logic_error("unbound expression input");
        std::array<double,p.workspace_size> w;
        local_run<P>(w,std::make_index_sequence<(p.count+chunk-1)/chunk>{});
        local_gather<P>(w,std::make_index_sequence<P::gather.size()>{});
        ((valid_[OI]=true),...);
    }
    // Each chunk is straight-line code, but the optimizer sees independent
    // functions instead of a single enormous inlined SSA function.
    template<class P,Index Start,class W,Index... J>
    FEM_EXPR_NOINLINE void blocked_chunk(W& w,std::index_sequence<J...>){
        (local_step<P,Start+J>(w),...);
    }
    template<Index BlockSize,class P,class W,Index... C>
    void blocked_run(W& w,std::index_sequence<C...>){
        (blocked_chunk<P,C*BlockSize>(w,std::make_index_sequence<
            ((P::value.count-C*BlockSize)<BlockSize?
             P::value.count-C*BlockSize:BlockSize)>{}),...);
    }
    template<Index BlockSize,bool Reuse,Index... OI>
    void evaluate_blocked_impl(std::index_sequence<OI...>){
        static_assert(BlockSize>0);
        using P=PlanImpl<Reuse,OI...>;constexpr auto& p=P::value;
        if((valid_[OI]&&...))return;
        if((bound_&p.required)!=p.required)throw std::logic_error("unbound expression input");
        std::array<double,p.workspace_size> w;
        blocked_run<BlockSize,P>(w,std::make_index_sequence<(p.count+BlockSize-1)/BlockSize>{});
        // Avoid an additional large unrolled gather function.
        for(Index j=0;j<p.gather.size();++j)output_[p.destination[j]]=w[p.gather[j]];
        ((valid_[OI]=true),...);
    }
    // A group contains nodes with identical input dependencies and output
    // reachability. Dependencies can only grow and reachability can only
    // shrink along edges; lexicographic sorting therefore preserves the DAG.
    static consteval auto make_incremental_plan(){
        static_assert(output_count<=64);
        using P=typename AllPlan<false,std::make_index_sequence<output_count>>::type;
        constexpr auto& p=P::value;
        struct Group {std::uint64_t deps{}, reach{}; Index first{},count{};};
        struct Result {
            std::array<Group,p.count> groups{};
            std::array<detail::Step,p.count> steps{};
            Index count{};
        } result;
        std::array<std::uint64_t,p.workspace_size> dep{},reach{};
        for(const auto& s:p.steps){
            if(s.op==Op::input){
                for(Index j=0;j<Graph::max_variables;++j)
                    if(program.base[j]!=detail::none && s.a>=program.base[j] &&
                       s.a-program.base[j]<program.extent[j])dep[s.dst]=std::uint64_t{1}<<j;
            }else if(s.op!=Op::constant)dep[s.dst]=dep[s.a]|dep[s.b];
        }
        // Full plan gathers every nonconstant unique output root.
        for(Index o=0;o<output_count;++o){
            const auto end=o+1==output_count?output_size:offsets[o+1];
            for(Index j=offsets[o];j<end;++j){
                const auto dst=layout.map[j];
                if(dst==detail::none)continue;
                // Full gather is in output slot order.
                if(p.destination[dst]!=dst)throw "unexpected full gather ordering";
                reach[p.gather[dst]]|=std::uint64_t{1}<<o;
            }
        }
        for(Index i=p.count;i-->0;){
            const auto s=p.steps[i];
            if(s.op!=Op::constant&&s.op!=Op::input){
                reach[s.a]|=reach[s.dst];reach[s.b]|=reach[s.dst];
            }
        }
        std::array<Index,p.count> group_of{};
        for(Index i=0;i<p.count;++i){
            const auto s=p.steps[i];const auto d=dep[s.dst],r=reach[s.dst];
            Index j=0;
            for(;j<result.count;++j)if(result.groups[j].deps==d&&result.groups[j].reach==r)break;
            if(j==result.count){result.groups[j]={d,r,0,0};++result.count;}
            ++result.groups[j].count;group_of[i]=j;
        }
        // Sort group indices, then scatter steps in original topological order.
        std::array<Index,p.count> order{},offset{};
        for(Index i=0;i<result.count;++i){
            Index j=i;
            while(j>0){
                const auto a=result.groups[order[j-1]],b=result.groups[i];
                if(a.deps<b.deps||(a.deps==b.deps&&a.reach>=b.reach))break;
                order[j]=order[j-1];--j;
            }
            order[j]=i;
        }
        auto unsorted=result.groups;
        Index next=0;
        for(Index i=0;i<result.count;++i){
            auto g=unsorted[order[i]];g.first=next;offset[order[i]]=next;
            next+=g.count;result.groups[i]=g;
        }
        for(Index i=0;i<p.count;++i)result.steps[offset[group_of[i]]++]=p.steps[i];
        return result;
    }
    struct IncrementalPlan {
        static constexpr auto raw=make_incremental_plan();
        static constexpr auto groups=[]{
            std::array<typename decltype(raw.groups)::value_type,raw.count> g{};
            for(Index i=0;i<g.size();++i)g[i]=raw.groups[i];
            return g;
        }();
        // Compatible with the existing straight-line scalar instruction emitter.
        static constexpr auto value=[]{
            struct Data {decltype(raw.steps) steps;};
            return Data{raw.steps};
        }();
    };
    template<Index G,Index BlockSize,class W,Index... C>
    void incremental_group(W& w,std::index_sequence<C...>){
        constexpr auto g=IncrementalPlan::groups[G];
        (blocked_chunk<IncrementalPlan,g.first+C*BlockSize>(w,
            std::make_index_sequence<((g.count-C*BlockSize)<BlockSize?
                g.count-C*BlockSize:BlockSize)>{}),...);
    }
    template<Index G,Index BlockSize,class W>
    void incremental_one(W& w,std::uint64_t requested){
        constexpr auto g=IncrementalPlan::groups[G];
        if(w.ready[G]||!(g.reach&requested))return;
        incremental_group<G,BlockSize>(w.values,
            std::make_index_sequence<(g.count+BlockSize-1)/BlockSize>{});
        w.ready[G]=true;w.executed+=g.count;
    }
    template<Index BlockSize,class W,Index... G>
    void incremental_run(W& w,std::uint64_t requested,std::index_sequence<G...>){
        (incremental_one<G,BlockSize>(w,requested),...);
    }
    // Direct dense output path: write from SSA workspace without compact gather.
    template<Index I,Index J,class P,class W> static FEM_EXPR_FORCE_INLINE double direct_component(const W& w){
        constexpr auto root=program.roots[offsets[I]+J];
        constexpr auto node=program.nodes[root];
        if constexpr(node.op==Op::constant)return node.value;
        else {
            constexpr auto slot=layout.map[offsets[I]+J];
            constexpr auto source=[] {
                for(Index n=0;n<P::gather.size();++n)if(P::destination[n]==slot)return P::gather[n];
                throw "missing output";
            }();
            return w[source];
        }
    }
    template<Index I,class P,class W,Index... J> static FEM_EXPR_FORCE_INLINE void direct_store(const W& w,double* dst,std::index_sequence<J...>){
        ((dst[J]=direct_component<I,J,P>(w)),...);
    }
    template<class P,class W,Index... I> static FEM_EXPR_FORCE_INLINE void direct_all(const W& w,const std::array<double*,output_count>& dst,std::index_sequence<I...>){
        (direct_store<I,P>(w,dst[I],std::make_index_sequence<std::tuple_element_t<I,OutputTuple>::size>{}),...);
    }
    template<class P,Index I,class W,class A> static FEM_EXPR_FORCE_INLINE void batch_step(W& w,const A& in){
        constexpr auto s=P::value.steps[I];
        if constexpr(s.op==Op::constant)w[s.dst].setConstant(s.value);
        else if constexpr(s.op==Op::input)w[s.dst]=in[s.a];
        else if constexpr(s.op==Op::add)w[s.dst]=w[s.a]+w[s.b];
        else if constexpr(s.op==Op::sub)w[s.dst]=w[s.a]-w[s.b];
        else if constexpr(s.op==Op::mul)w[s.dst]=w[s.a]*w[s.b];
        else if constexpr(s.op==Op::div)w[s.dst]=w[s.a]/w[s.b];
        else for(Index lane=0;lane<static_cast<Index>(w[s.dst].size());++lane)w[s.dst][lane]=detail::rotation_scalar(s.op,w[s.a][lane]);
    }
    template<class P,Index Start,class W,class A,Index... J> static FEM_EXPR_FORCE_INLINE void batch_chunk(W& w,const A& in,std::index_sequence<J...>){
        (batch_step<P,Start+J>(w,in),...);
    }
    template<class P,class W,class A,Index... C> static FEM_EXPR_FORCE_INLINE void batch_run(W& w,const A& in,std::index_sequence<C...>){
        (batch_chunk<P,C*chunk>(w,in,std::make_index_sequence<((P::value.count-C*chunk)<chunk?(P::value.count-C*chunk):chunk)>{}),...);
    }
    template<class P,class W,class A,Index... J> static FEM_EXPR_FORCE_INLINE void batch_gather(const W& w,A& out,std::index_sequence<J...>){
        ((out[P::destination[J]]=w[P::gather[J]]),...);
    }
    template<Index I,Index J> FEM_EXPR_FORCE_INLINE double output_component() const {
        constexpr auto k=offsets[I]+J;
        constexpr auto slot=layout.map[k];
        if constexpr(slot==detail::none)return layout.constants[k];
        else return output_[slot];
    }
    template<Index I,class S,Index... J> void expand_output(Tensor<S>& r,std::index_sequence<J...>) const {
        ((r[J]=output_component<I,J>()),...);
    }
public:
    // Workspace belongs to a single kernel instance and a single worker.
    // Bind through this session only, so invalidation and values stay coherent.
    class IncrementalSession {
        using P=typename AllPlan<false,std::make_index_sequence<output_count>>::type;
        Kernel& owner_;
        std::array<double,P::value.workspace_size> values{};
        std::array<bool,IncrementalPlan::groups.size()> ready{};
        Index executed=0;
        friend class Kernel;
    public:
        explicit IncrementalSession(Kernel& k):owner_(k){
            owner_.valid_.fill(false);
        }
        IncrementalSession(const IncrementalSession&)=delete;
        IncrementalSession& operator=(const IncrementalSession&)=delete;
        static constexpr Index group_count=IncrementalPlan::groups.size();
        static constexpr Index value_count=P::value.workspace_size;
        Index last_steps()const{return executed;}
        template<class T,class S> void bind(T v,const Tensor<S>& x){
            constexpr auto bit=std::uint64_t{1}<<T::id;
            constexpr auto start=program.base[T::id];
            bool changed=!(owner_.bound_&bit);
            // Exact bitwise equality also handles signed zero and NaNs safely.
            for(Index i=0;i<T::size&&!changed;++i)
                changed=std::bit_cast<std::uint64_t>(owner_.input_[start+i])!=
                        std::bit_cast<std::uint64_t>(x[i]);
            if(!changed)return;
            owner_.bind(v,x);
            for(Index i=0;i<ready.size();++i)
                if(IncrementalPlan::groups[i].deps&bit)ready[i]=false;
        }
        template<Index... OI> void evaluate(){
            static_assert(sizeof...(OI)>0&&((OI<output_count)&&...));
            executed=0;
            if((owner_.valid_[OI]&&...))return;
            constexpr auto required=(dependencies[OI]|...);
            if((owner_.bound_&required)!=required)throw std::logic_error("unbound expression input");
            constexpr auto requested=((std::uint64_t{1}<<OI)|...);
            owner_.template incremental_run<256>(*this,requested,
                std::make_index_sequence<group_count>{});
            auto gather=[&](Index o){
                if(owner_.valid_[o])return;
                const auto end=o+1==output_count?output_size:offsets[o+1];
                for(Index j=offsets[o];j<end;++j){
                    const auto dst=layout.map[j];
                    if(dst!=detail::none)owner_.output_[dst]=values[P::value.gather[dst]];
                }
                owner_.valid_[o]=true;
            };
            (gather(OI),...);
        }
        template<Index I> auto get()const{return owner_.template get<I>();}
    };
    // Structural equivalence is exact at scalar DAG level, not numerical.
    template<Index I> static constexpr auto component_map=[] {
        using S=typename std::tuple_element_t<I,OutputTuple>::shape;
        std::array<Index,S::size> map{};
        for(Index j=0;j<S::size;++j)map[j]=layout.map[offsets[I]+j];
        return map;
    }();
    template<Index I> static constexpr bool symmetric=[] {
        using S=typename std::tuple_element_t<I,OutputTuple>::shape;
        if constexpr(S::rank!=2)return false;
        else if constexpr(S::dims[0]!=S::dims[1])return false;
        else {
            constexpr Index n=S::dims[0];
            for(Index a=0;a<n;++a)for(Index b=0;b<n;++b)
                if(program.roots[offsets[I]+a*n+b]!=program.roots[offsets[I]+b*n+a])return false;
            return true;
        }
    }();
    template<Index I> static constexpr bool diagonal=[] {
        using S=typename std::tuple_element_t<I,OutputTuple>::shape;
        if constexpr(S::rank!=2)return false;
        else {
            for(Index a=0;a<S::dims[0];++a)for(Index b=0;b<S::dims[1];++b)
                if(a!=b && program.roots[offsets[I]+a*S::dims[1]+b]!=0)return false;
            return true;
        }
    }();
    template<Index I,Index Block> static constexpr bool repeated_diagonal_blocks=[] {
        static_assert(Block>0);
        using S=typename std::tuple_element_t<I,OutputTuple>::shape;
        if constexpr(S::rank!=2)return false;
        else if constexpr(S::dims[0]!=S::dims[1] || S::dims[0]%Block!=0)return false;
        else {
            constexpr Index n=S::dims[0];
            for(Index a=0;a<n;++a)for(Index b=0;b<n;++b){
                const auto expected=a/Block==b/Block?program.roots[offsets[I]+(a%Block)*n+b%Block]:0;
                if(program.roots[offsets[I]+a*n+b]!=expected)return false;
            }
            return true;
        }
    }();
    template<Index I,Index Block> static constexpr bool scalar_identity_blocks=[] {
        static_assert(Block>0);
        using S=typename std::tuple_element_t<I,OutputTuple>::shape;
        if constexpr(S::rank!=2)return false;
        else if constexpr(S::dims[0]%Block!=0 || S::dims[1]%Block!=0)return false;
        else {
            constexpr Index n=S::dims[1];
            for(Index a=0;a<S::dims[0];++a)for(Index b=0;b<n;++b){
                const auto expected=a%Block==b%Block?program.roots[offsets[I]+(a/Block*Block)*n+b/Block*Block]:0;
                if(program.roots[offsets[I]+a*n+b]!=expected)return false;
            }
            return true;
        }
    }();
    template<Index I> class OutputView {
        const Kernel* owner;
    public:
        using shape=typename std::tuple_element_t<I,OutputTuple>::shape;
        explicit OutputView(const Kernel& k):owner(&k){}
        double operator[](Index j)const{
            if(!owner->valid_[I])throw std::logic_error("invalid output view");
            const auto idx=offsets[I]+j;const auto slot=layout.map[idx];
            return slot==detail::none?layout.constants[idx]:owner->output_[slot];
        }
        double operator()(Index i,Index j)const requires(shape::rank==2){return (*this)[i*shape::dims[1]+j];}
        template<Index J> double component() const {
            static_assert(J<shape::size);
            if(!owner->valid_[I])throw std::logic_error("invalid output view");
            return owner->template output_component<I,J>();
        }
    };
    template<Expr R> auto view(R)const{return OutputView<detail::type_index<R,E...>()>(*this);}
    // Batch values are fixed-size Eigen arrays (or compatible packet types).
    // No Eigen dependency in this header; packing is explicit and outside the DAG.
    template<class Packet> using BatchInput=std::array<Packet,input_size>;
    template<class Packet> using BatchOutput=std::array<Packet,layout.count>;
    template<class Packet,class T,class S> static void pack(BatchInput<Packet>& dst,T,const Tensor<S>& x,Index lane){
        static_assert((std::same_as<T,V>||...) && std::same_as<typename T::shape,S>);
        constexpr auto start=program.base[T::id];
        for(Index i=0;i<T::size;++i)dst[start+i][lane]=x[i];
    }
    template<Expr T,class Packet> static const Packet& batch_input(T,const BatchInput<Packet>& in,Index j){
        static_assert((std::same_as<T,V>||...));
        return in[program.base[T::id]+j];
    }
    template<class Packet,bool Reuse=true> static void evaluate_batch(const BatchInput<Packet>& in,BatchOutput<Packet>& out){
        using P=typename AllPlan<Reuse,std::make_index_sequence<output_count>>::type;
        std::array<Packet,P::value.workspace_size> w;
        batch_run<P>(w,in,std::make_index_sequence<(P::value.count+chunk-1)/chunk>{});
        batch_gather<P>(w,out,std::make_index_sequence<P::gather.size()>{});
    }
    template<Expr R,class Packet> static double batch_component(R,const BatchOutput<Packet>& out,Index j,Index lane){
        constexpr auto I=detail::type_index<R,E...>();
        const auto idx=offsets[I]+j;const auto slot=layout.map[idx];
        return slot==detail::none?layout.constants[idx]:out[slot][lane];
    }
    template<Index I,Index J,class Packet> static FEM_EXPR_FORCE_INLINE Packet batch_packet(const BatchOutput<Packet>& out){
        constexpr auto idx=offsets[I]+J;constexpr auto slot=layout.map[idx];
        if constexpr(slot==detail::none){Packet p;p.setConstant(layout.constants[idx]);return p;}
        else return out[slot];
    }
    template<Index I,Index VariableId> static constexpr bool independent_of=(dependencies[I] & (std::uint64_t{1}<<VariableId))==0;
    static constexpr Index graph_nodes=program.count;
    static constexpr Index live_graph_nodes=program.live_count;
    static constexpr unsigned selected_rewrite=program.rewrite;
    static constexpr Index factor_rewrites=program.factored, canonical_rewrites=program.canonicalized;
    // Run graph construction as ordinary C++ for compiler diagnostics.
    // These measurements do not instantiate alternative unrolled kernels.
    static auto inspect_graph(unsigned rewrite){return build_candidate(rewrite);}
    static constexpr Index lowered_expressions=program.expression_count;
    static constexpr Index lowering_cache_hits=program.expression_hits;
    static constexpr Index workspace_size=FullPlan::value.workspace_size;
    static constexpr Index full_steps=FullPlan::value.count;
    template<Index... OI> static constexpr Index steps=Plan<OI...>::value.count;
    template<Index... OI> static constexpr Index scratch_size=Plan<OI...>::value.workspace_size;
    static constexpr Index stored_output_components=layout.count;
    template<Index I,Index A,Index B> static constexpr bool identical_components=[] {
        static_assert(I<output_count && A<std::tuple_element_t<I,OutputTuple>::size && B<std::tuple_element_t<I,OutputTuple>::size);
        return program.roots[offsets[I]+A]==program.roots[offsets[I]+B];
    }();
    template<Index I> static constexpr auto sparsity=[] {
        static_assert(I<output_count);
        std::array<bool,std::tuple_element_t<I,OutputTuple>::size> r{};
        for(Index j=0;j<r.size();++j)r[j]=layout.nonzero[offsets[I]+j];
        return r;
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
    // Stateless with respect to the cached outputs: always evaluates, never
    // marks get() outputs valid. Each destination is a dense row-major buffer.
    // Destinations must be disjoint and sized for the declared output shapes.
    template<bool Reuse=false> void evaluate_into(const std::array<double*,output_count>& dst){
        using P=typename AllPlan<Reuse,std::make_index_sequence<output_count>>::type;
        constexpr auto& p=P::value;
        if((bound_&p.required)!=p.required)throw std::logic_error("unbound expression input");
        std::array<double,p.workspace_size> w;
        local_run<P>(w,std::make_index_sequence<(p.count+chunk-1)/chunk>{});
        direct_all<P>(w,dst,std::make_index_sequence<output_count>{});
    }
    // Large graphs can use the same compact schedule without instantiating
    // thousands of C++ instruction templates. No runtime graph construction.
    template<Index... OI> void evaluate_schedule(){
        using P=PlanImpl<true,OI...>;constexpr auto& p=P::value;
        if((bound_&p.required)!=p.required)throw std::logic_error("unbound expression input");
        std::array<double,p.workspace_size> w;
        for(const auto& s:p.steps){
            switch(s.op){
                case Op::constant:w[s.dst]=s.value;break;
                case Op::input:w[s.dst]=input_[s.a];break;
                case Op::add:w[s.dst]=w[s.a]+w[s.b];break;
                case Op::sub:w[s.dst]=w[s.a]-w[s.b];break;
                case Op::mul:w[s.dst]=w[s.a]*w[s.b];break;
                case Op::div:w[s.dst]=w[s.a]/w[s.b];break;
                default:w[s.dst]=detail::rotation_scalar(s.op,w[s.a]);break;
            }
        }
        for(Index j=0;j<p.gather.size();++j)output_[p.destination[j]]=w[p.gather[j]];
        ((valid_[OI]=true),...);
    }
    // Algebraic finite regular-domain optimization, not strict IEEE equivalence.
    // Only repeated denominators are replaced by a shared reciprocal.
    void evaluate_into_reciprocal(const std::array<double*,output_count>& dst){
        using P=typename AllPlan<false,std::make_index_sequence<output_count>>::type;
        constexpr auto& p=P::value;
        if((bound_&p.required)!=p.required)throw std::logic_error("unbound expression input");
        std::array<double,p.workspace_size> w;
        std::array<double,ReciprocalPlan<P>::plan.second> r;
        reciprocal_run<P>(w,r,std::make_index_sequence<(p.count+chunk-1)/chunk>{});
        direct_all<P>(w,dst,std::make_index_sequence<output_count>{});
    }
    static constexpr Index shared_reciprocals=ReciprocalPlan<typename AllPlan<false,std::make_index_sequence<output_count>>::type>::plan.second;
    // Statically dispatched unrolled chunks. No opcode interpreter.
    template<Index BlockSize=256,bool Reuse=false,Index... OI>
    void evaluate_blocked(){
        if constexpr(sizeof...(OI)==0)
            evaluate_blocked_impl<BlockSize,Reuse>(std::make_index_sequence<output_count>{});
        else
            evaluate_blocked_impl<BlockSize,Reuse>(std::index_sequence<OI...>{});
    }
    template<bool Reuse=true> void evaluate_local(){evaluate_local_impl<Reuse>(std::make_index_sequence<output_count>{});}
    template<bool Reuse=true,Expr... R> requires(sizeof...(R)>0) void evaluate_local(R...){
        evaluate_local_impl<Reuse>(std::index_sequence<detail::type_index<R,E...>()...>{});
    }
    template<Index I> auto get_unrolled() const {
        static_assert(I<output_count);if(!valid_[I])throw std::logic_error("output not evaluated or invalidated");
        using S=typename std::tuple_element_t<I,OutputTuple>::shape;
        Tensor<S> r;
        expand_output<I>(r,std::make_index_sequence<S::size>{});return r;
    }
    template<Expr R> auto get_unrolled(R) const {return get_unrolled<detail::type_index<R,E...>()>();}
    template<Index I> static constexpr Index ssa_workspace_size=PlanImpl<false,I>::value.workspace_size;
};
template<unsigned Optimize=0,class... V,class... E> constexpr auto compile(Inputs<V...>,Outputs<E...>){return Kernel<Inputs<V...>,Outputs<E...>,Optimize>{};}
}

#undef FEM_EXPR_FORCE_INLINE
#undef FEM_EXPR_NOINLINE
