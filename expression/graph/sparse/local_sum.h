#pragma once
#include "../plan.h"
#include "../kernels.h"
#include <bit>
#include <cstdint>
#include <vector>
#include <type_traits>
#include "component.h"
#include "term.h"

namespace fem::tensor_expression::detail {

template<Index Width>
struct LocalSum {
    std::array<Term,Width> terms{};
    Index count=0;
    double constant=0.;

    constexpr void add(Component a,Component b,double scale=1.) {
        if ((a.fixed() && a.constant==0.) || (b.fixed() && b.constant==0.) || scale==0.) return;
        if (a.fixed() && b.fixed()) {
            constant+=scale*a.constant*b.constant;
            return;
        }
        if (a.fixed()) { scale*=a.constant; a=b; b={invalid_node,1.}; }
        if (b.fixed()) { scale*=b.constant; b.slot=invalid_node; }
        if (b.slot!=invalid_node && a.slot>b.slot) std::swap(a,b);
        // Keep terms ordered by their input slots. This recognizes symmetric
        // contractions and repeated blocks without an arithmetic expression DAG.
        Index i=0;
        for (;i<count;++i) {
            auto& t=terms[i];
            if (t.a==a.slot && t.b==b.slot) { t.scale+=scale;return; }
            if (t.a>a.slot || (t.a==a.slot && t.b>b.slot)) break;
        }
        if (count==Width) throw std::logic_error("local contraction capacity exceeded");
        for (Index j=count;j>i;--j) terms[j]=terms[j-1];
        terms[i]={a.slot,b.slot,scale};
        ++count;
    }

    constexpr void linear(Component a,double scale=1.) { add(a,{invalid_node,1.},scale); }

    constexpr void simplify() {
        Index out=0;
        for (Index i=0;i<count;++i) if (terms[i].scale!=0.) terms[out++]=terms[i];
        count=out;
        if (constant==0.) constant=0.; // canonicalize negative zero
    }

    constexpr std::uint64_t hash() const {
        std::uint64_t h=0xcbf29ce484222325ULL;
        const auto mix=[&](std::uint64_t x) { h=(h^x)*0x100000001b3ULL; };
        mix(std::bit_cast<std::uint64_t>(constant));mix(count);
        for (Index i=0;i<count;++i) {
            mix(terms[i].a);mix(terms[i].b);mix(std::bit_cast<std::uint64_t>(terms[i].scale));
        }
        return h;
    }
};

} // namespace fem::tensor_expression::detail
