#pragma once
#include "../core/shape.h"
#include <array>
#include <bit>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <cmath>
namespace fem::expression::detail {
using Id = std::uint32_t;
inline constexpr Id none = std::numeric_limits<Id>::max();
enum class Op : unsigned char { constant, input, add, sub, mul, div,
    sinc2, sinc2_d1, sinc2_d2, cosc2, cosc2_d1, cosc2_d2 };
inline double rotation_scalar(Op op,double t){
    const bool a=op==Op::sinc2||op==Op::sinc2_d1||op==Op::sinc2_d2;
    const int order=(op==Op::sinc2_d2||op==Op::cosc2_d2)?2:
                    (op==Op::sinc2_d1||op==Op::cosc2_d1)?1:0;
    // Entire analytic functions of squared angle; use series near zero.
    if(t<0.25){
        double term=1.0;
        const int offset=a?1:2;
        for(int k=2;k<=2*order+offset;++k)term/=k;
        if(order==1)term=-term;
        if(order==2)term*=2.0;
        double result=term;
        for(int n=order;n<order+9;++n){
            term*= -t*double(n+1)/(double(n+1-order)*double(2*n+offset+1)*double(2*n+offset+2));
            result+=term;
        }
        return result;
    }
    const double r=std::sqrt(t),s=std::sin(r),c=std::cos(r);
    if(a){
        if(order==0)return s/r;
        if(order==1)return (r*c-s)/(2*t*r);
        return (-t*s-3*r*c+3*s)/(4*t*t*r);
    }
    if(order==0)return (1-c)/t;
    if(order==1)return (0.5*r*s+c-1)/(t*t);
    return (t*c-5*r*s-8*c+8)/(4*t*t*t);
}
struct Node { Op op{}; Id a{}, b{}; double value{}; constexpr bool operator==(const Node&) const = default; };
// Scalar IR used only during C++ constant evaluation. Tensor-level public nodes lower into it.
struct Graph {
    static constexpr Index capacity = 65536, hash_size = 262144, max_variables = 64, max_rank = 16;
    std::array<Node,capacity> nodes{};
    std::array<Id,hash_size> table{}; // id+1, 0 means empty
    std::array<Id,max_variables> base{}, extent{}, rank{};
    std::array<std::array<Index,max_rank>,max_variables> dims{};
    // Cache expression identities, not numerical values. A pointer to a
    // distinct inline constexpr object is an exact C++ type token; no hashes
    // of compiler-dependent type names and no possibility of hash collisions.
    static constexpr Index expression_capacity=8192, expression_values_capacity=131072;
    struct ExpressionEntry {const void* type=nullptr; Id offset=0;};
    std::array<ExpressionEntry,expression_capacity> expressions{};
    std::array<Id,expression_values_capacity> expression_values{};
    Index expression_count=0, expression_values_count=0, expression_hits=0;
    Id count=0, input_count=0;
    unsigned rewrite=0; // 1: factor; 2: bounded associative canonicalization
    Index factored=0, canonicalized=0;
    constexpr Graph() { base.fill(none); constant(0); constant(1); }
    static constexpr std::uint64_t mix(std::uint64_t x) {
        x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL; x ^= x >> 27; x *= 0x94d049bb133111ebULL; return x ^ (x>>31);
    }
    constexpr Index hash(Node n) const {
        return (mix(static_cast<unsigned>(n.op)) ^ mix((std::uint64_t(n.a)<<32)|n.b) ^
                mix(std::bit_cast<std::uint64_t>(n.value))) & (hash_size-1);
    }
    constexpr Id lookup(Node n) const {
        auto h=hash(n);
        while(table[h]){const auto i=table[h]-1;if(nodes[i]==n)return i;h=(h+1)&(hash_size-1);}
        return none;
    }
    constexpr Id intern(Node n) {
        auto h=hash(n);
        while(table[h]) { Id i=table[h]-1; if(nodes[i]==n) return i; h=(h+1)&(hash_size-1); }
        if(count==capacity) throw "graph capacity exceeded";
        nodes[count]=n; table[h]=count+1; return count++;
    }
    constexpr Id constant(double v) { return intern({Op::constant,0,0,v==0?0:v}); }
    constexpr bool is_const(Id a) const { return nodes[a].op==Op::constant; }
    template<class S> constexpr void register_variable(Id variable) {
        static_assert(S::rank<=max_rank);
        if(variable>=max_variables) throw "variable ID too large";
        if(base[variable]==none) {
            base[variable]=input_count; extent[variable]=S::size; rank[variable]=S::rank;
            input_count+=S::size;
            for(Index i=0;i<S::rank;++i)dims[variable][i]=S::dims[i];
        } else {
            if(rank[variable]!=S::rank || extent[variable]!=S::size)throw "variable shape mismatch";
            for(Index i=0;i<S::rank;++i)if(dims[variable][i]!=S::dims[i])throw "variable shape mismatch";
        }
    }
    constexpr Id input(Id variable, Id component) {
        if(variable>=max_variables || base[variable]==none || component>=extent[variable])throw "invalid input component";
        return intern({Op::input,base[variable]+component,0,0});
    }
    constexpr Id binary(Op op,Id a,Id b) {
        // Algebraic (finite, regular domain) semantics; not strict IEEE NaN/signed-zero preservation.
        if(op==Op::add) { if(a==0)return b; if(b==0)return a; }
        if(op==Op::sub) { if(b==0)return a; if(a==b)return 0; }
        if(op==Op::mul) { if(a==0||b==0)return 0; if(a==1)return b; if(b==1)return a; }
        if(op==Op::div) { if(a==0)return 0; if(b==1)return a; }
        if(is_const(a)&&is_const(b)) {
            double x=nodes[a].value,y=nodes[b].value;
            switch(op) { case Op::add:return constant(x+y); case Op::sub:return constant(x-y); case Op::mul:return constant(x*y); case Op::div:if(y!=0)return constant(x/y);break; default:break; }
        }
        if((op==Op::add||op==Op::mul)&&b<a) { auto t=a;a=b;b=t; }
        return intern({op,a,b,0});
    }
    constexpr Id unary(Op op,Id a){return intern({op,a,0,0});}
    constexpr Id existing_binary(Op op,Id a,Id b)const{
        if((op==Op::add||op==Op::mul)&&b<a){auto t=a;a=b;b=t;}
        return lookup({op,a,b,0});
    }
    // Candidate local rewrite; the compiler compares total reachable
    // operation count against the baseline before accepting it.
    constexpr Id factor_pair(Op op,Id a,Id b){
        if(!(rewrite&1))return none;
        const auto x=nodes[a],y=nodes[b];
        if(x.op==Op::mul&&y.op==Op::mul){
            for(Id i:{x.a,x.b})for(Id j:{y.a,y.b})if(i==j){
                const Id u=i==x.a?x.b:x.a,v=j==y.a?y.b:y.a;
                ++factored;
                return binary(Op::mul,i,binary(op,u,v));
            }
        }
        if(x.op==Op::div&&y.op==Op::div&&x.b==y.b){
            ++factored;return binary(Op::div,binary(op,x.a,y.a),x.b);
        }
        return none;
    }
    // Bounded three-term normalization, no recursive expansion. Existing
    // CSE pairs have priority over a new canonical pair.
    constexpr Id associate(Op op,Id a,Id b){
        if(!(rewrite&2))return none;
        if(nodes[a].op!=op&&nodes[b].op==op){auto t=a;a=b;b=t;}
        if(nodes[a].op!=op||nodes[b].op==op)return none;
        std::array<Id,3> t{nodes[a].a,nodes[a].b,b};
        for(Index i=1;i<3;++i)for(Index j=i;j>0&&t[j]<t[j-1];--j){auto z=t[j];t[j]=t[j-1];t[j-1]=z;}
        Id x=t[0],y=t[1],z=t[2];
        if(existing_binary(op,x,y)==none){
            if(existing_binary(op,x,z)!=none){auto v=y;y=z;z=v;}
            else if(existing_binary(op,y,z)!=none){auto v=x;x=y;y=z;z=v;}
        }
        ++canonicalized;
        return binary(op,binary(op,x,y),z);
    }
    constexpr Id add(Id a,Id b){
        if(a==b)return mul(constant(2),a);
        if(a==0||b==0)return binary(Op::add,a,b);
        if(rewrite){if(auto r=existing_binary(Op::add,a,b);r!=none)return r;
            if(auto r=factor_pair(Op::add,a,b);r!=none)return r;
            if(auto r=associate(Op::add,a,b);r!=none)return r;}
        return binary(Op::add,a,b);
    }
    constexpr Id sub(Id a,Id b){
        if(a==b||b==0)return binary(Op::sub,a,b);
        if(rewrite){if(auto r=existing_binary(Op::sub,a,b);r!=none)return r;
            if(auto r=factor_pair(Op::sub,a,b);r!=none)return r;}
        return binary(Op::sub,a,b);
    }
    constexpr Id mul(Id a,Id b){
        if(rewrite&&a>1&&b>1){
            if(auto r=existing_binary(Op::mul,a,b);r!=none)return r;
            if(auto r=associate(Op::mul,a,b);r!=none)return r;
        }
        return binary(Op::mul,a,b);
    }
    constexpr Id div(Id a,Id b){return binary(Op::div,a,b);}
};
// Only stateless, type-defined expression nodes are supported by this IR.
// The token's address is used solely for equality during graph construction.
template<class E> inline constexpr unsigned char expression_token=0;
template<class E> constexpr auto lower(Graph& g){
    constexpr auto token=static_cast<const void*>(&expression_token<E>);
    // Recent nodes are often accessed repeatedly by adjacent tensor components.
    for(Index i=g.expression_count;i-->0;){
        if(g.expressions[i].type==token){
            ++g.expression_hits;
            std::array<Id,E::size> out{};
            const auto start=g.expressions[i].offset;
            for(Index j=0;j<E::size;++j)out[j]=g.expression_values[start+j];
            return out;
        }
    }
    const auto out=E::lower(g);
    if(g.expression_count==Graph::expression_capacity ||
       g.expression_values_count+E::size>Graph::expression_values_capacity)
        throw "expression lowering cache capacity exceeded";
    const auto start=g.expression_values_count;
    for(auto id:out)g.expression_values[g.expression_values_count++]=id;
    g.expressions[g.expression_count++]={token,static_cast<Id>(start)};
    return out;
}
// One memoized symbolic forward sweep per scalar input component.
struct DerivativeSweep {
    Graph& g; Id variable;
    std::array<Id,Graph::capacity> memo{}; // id+1
    constexpr Id diff(Id i) {
        if(memo[i])return memo[i]-1;
        const Node n=g.nodes[i]; Id r=0;
        switch(n.op) {
            case Op::constant:break;
            case Op::input:r=Id(i==variable);break;
            case Op::add:r=g.add(diff(n.a),diff(n.b));break;
            case Op::sub:r=g.sub(diff(n.a),diff(n.b));break;
            case Op::mul:{ Id da=diff(n.a),db=diff(n.b);r=g.add(g.mul(da,n.b),g.mul(n.a,db));break; }
            case Op::div:{ Id da=diff(n.a),db=diff(n.b); if(db==0)r=g.div(da,n.b); else r=g.div(g.sub(g.mul(da,n.b),g.mul(n.a,db)),g.mul(n.b,n.b));break; }
            case Op::sinc2:case Op::sinc2_d1:case Op::cosc2:case Op::cosc2_d1:{
                const auto da=diff(n.a);
                if(da!=0)r=g.mul(g.unary(static_cast<Op>(static_cast<unsigned>(n.op)+1),n.a),da);
                break;
            }
            case Op::sinc2_d2:case Op::cosc2_d2:
                if(diff(n.a)!=0)throw "rotation derivative order > 2";
                break;
        }
        memo[i]=r+1; return r;
    }
};
constexpr auto reverse_gradient(Graph& g,Id root){
    const Id end=g.count;
    std::array<Id,Graph::capacity> a{};a[root]=1;
    for(Id i=end;i-->0;){
        if(a[i]==0)continue;
        const Node n=g.nodes[i];const Id w=a[i];
        auto accum=[&](Id j,Id x){a[j]=g.add(a[j],x);};
        switch(n.op){
            case Op::constant:case Op::input:break;
            case Op::add:accum(n.a,w);accum(n.b,w);break;
            case Op::sub:accum(n.a,w);accum(n.b,g.sub(0,w));break;
            case Op::mul:accum(n.a,g.mul(w,n.b));accum(n.b,g.mul(w,n.a));break;
            case Op::div:accum(n.a,g.div(w,n.b));accum(n.b,g.sub(0,g.div(g.mul(w,n.a),g.mul(n.b,n.b))));break;
            case Op::sinc2:case Op::sinc2_d1:case Op::cosc2:case Op::cosc2_d1:
                accum(n.a,g.mul(w,g.unary(static_cast<Op>(static_cast<unsigned>(n.op)+1),n.a)));break;
            case Op::sinc2_d2:case Op::cosc2_d2:throw "rotation derivative order > 2";
        }
    }
    return a;
}
}
