#pragma once
#include "../core/shape.h"
#include <array>
#include <bit>
#include <cstdint>
#include <limits>
#include <stdexcept>
namespace fem::expression::detail {
using Id = std::uint32_t;
inline constexpr Id none = std::numeric_limits<Id>::max();
enum class Op : unsigned char { constant, input, add, sub, mul, div };
struct Node { Op op{}; Id a{}, b{}; double value{}; constexpr bool operator==(const Node&) const = default; };
// Scalar IR used only during C++ constant evaluation. Tensor-level public nodes lower into it.
struct Graph {
    static constexpr Index capacity = 32768, hash_size = 131072, max_variables = 64, max_rank = 16;
    std::array<Node,capacity> nodes{};
    std::array<Id,hash_size> table{}; // id+1, 0 means empty
    std::array<Id,max_variables> base{}, extent{}, rank{};
    std::array<std::array<Index,max_rank>,max_variables> dims{};
    Id count=0, input_count=0;
    constexpr Graph() { base.fill(none); constant(0); constant(1); }
    static constexpr std::uint64_t mix(std::uint64_t x) {
        x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL; x ^= x >> 27; x *= 0x94d049bb133111ebULL; return x ^ (x>>31);
    }
    constexpr Id intern(Node n) {
        auto h = (mix(static_cast<unsigned>(n.op)) ^ mix((std::uint64_t(n.a)<<32)|n.b) ^ mix(std::bit_cast<std::uint64_t>(n.value))) & (hash_size-1);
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
    constexpr Id add(Id a,Id b){return binary(Op::add,a,b);}
    constexpr Id sub(Id a,Id b){return binary(Op::sub,a,b);}
    constexpr Id mul(Id a,Id b){return binary(Op::mul,a,b);}
    constexpr Id div(Id a,Id b){return binary(Op::div,a,b);}
};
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
        }
        memo[i]=r+1; return r;
    }
};
}
