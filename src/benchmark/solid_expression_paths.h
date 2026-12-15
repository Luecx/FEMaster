#pragma once
#include "../../expression/examples/compact_hex8.h"
namespace solid_bench_detail {
namespace ex=fem::expression;
template<class D> auto as_tensor(const Eigen::MatrixBase<D>& x) {
    ex::Tensor<ex::Shape<D::RowsAtCompileTime,D::ColsAtCompileTime>> r;
    for(int i=0;i<x.rows();++i) for(int j=0;j<x.cols();++j) r(i,j)=x(i,j);
    return r;
}
template<class K,class R,class E,class B,class G> void extract(K& k,R& r,E e,B b,G g) {
    r.E=k.get_unrolled(e); r.B=k.get_unrolled(b); r.G=k.get_unrolled(g);
}
struct AlternativePaths {
    brick::SolidKernel original;
    brick::factored::Kernel factored;
    brick::staged::GeometryKernel scalar_geometry;
    brick::staged::ShapeKernel shape;
    brick::staged::StrainKernel strain;
    brick::hybrid::GeometryKernel tensor_geometry;
    brick::hybrid::KinematicsKernel tensor_kinematics;
    brick::pullback::Kernel pullback;
    brick::structured::LocalKernel local;
    brick::generic::Kernel generic;
    template<int Mode,class C,class R> void run(const C& c,R& r) {
        using brick::X; using brick::u; using brick::xi; using brick::S;
        if constexpr(Mode>=4 && Mode<=6) {
            original.bind(X,c.X); original.bind(u,c.u); original.bind(xi,c.xi); original.bind(S,c.S);
            if constexpr(Mode==4) original.evaluate();
            if constexpr(Mode==5) original.evaluate_local<true>();
            if constexpr(Mode==6) original.evaluate_local<false>();
            extract(original,r,brick::E,brick::B,brick::Kgeo);
            r.det=original.get_unrolled(brick::detJ)[0];
        } else if constexpr(Mode==7) {
            factored.bind(X,c.X); factored.bind(u,c.u); factored.bind(xi,c.xi); factored.bind(S,c.S);
            factored.evaluate_local<false>();
            extract(factored,r,brick::factored::E,brick::factored::B,brick::factored::G);
            r.det=factored.get_unrolled(brick::factored::detJ)[0];
        } else if constexpr(Mode==8) {
            scalar_geometry.bind(X,c.X); scalar_geometry.bind(xi,c.xi);
            scalar_geometry.evaluate_local<false>();
            r.det=scalar_geometry.get_unrolled(brick::staged::detJ)[0];
            run_strain(c,scalar_geometry.get_unrolled(brick::staged::grad),r);
        } else if constexpr(Mode==9) {
            shape.bind(xi,c.xi); shape.evaluate_local<false>();
            tensor_geometry.bind(X,c.Xe);
            tensor_geometry.bind(brick::hybrid::dN,shape.get_unrolled(brick::staged::dN));
            tensor_geometry.evaluate();
            r.det=tensor_geometry.get(brick::hybrid::detJ);
            run_strain(c,as_tensor(tensor_geometry.get(brick::hybrid::grad)),r);
        } else if constexpr(Mode==10) {
            shape.bind(xi,c.xi); shape.evaluate_local<false>();
            tensor_kinematics.bind(X,c.Xe); tensor_kinematics.bind(u,c.ue);
            tensor_kinematics.bind(brick::hybrid::dN,shape.get_unrolled(brick::staged::dN));
            tensor_kinematics.evaluate();
            r.det=tensor_kinematics.get(brick::hybrid::detJ);
            pullback.bind(brick::pullback::F,as_tensor(tensor_kinematics.get(brick::hybrid::F)));
            pullback.bind(brick::staged::g,as_tensor(tensor_kinematics.get(brick::hybrid::grad)));
            pullback.bind(S,c.S);
            pullback.evaluate_local<false>();
            extract(pullback,r,brick::pullback::E,brick::pullback::B,brick::pullback::G);
        } else if constexpr(Mode==11 || Mode==12){
            original.bind(X,c.X); original.bind(u,c.u); original.bind(xi,c.xi); original.bind(S,c.S);
            const std::array<double*,4> dst{r.E.values.data(),r.B.values.data(),r.G.values.data(),&r.det};
            if constexpr(Mode==11)original.evaluate_into(dst);
            else original.evaluate_into_reciprocal(dst);
        } else if constexpr(Mode==13){
            factored.bind(X,c.X); factored.bind(u,c.u); factored.bind(xi,c.xi); factored.bind(S,c.S);
            factored.evaluate_into_reciprocal({r.E.values.data(),r.B.values.data(),r.G.values.data(),&r.det});
        } else if constexpr(Mode==14 || Mode==15){
            shape.bind(xi,c.xi); shape.evaluate_local<false>();
            tensor_kinematics.bind(X,c.Xe); tensor_kinematics.bind(u,c.ue);
            tensor_kinematics.bind(brick::hybrid::dN,shape.get_unrolled(brick::staged::dN));
            tensor_kinematics.evaluate();
            r.det=tensor_kinematics.get(brick::hybrid::detJ);
            const auto& grad=tensor_kinematics.get(brick::hybrid::grad);
            if constexpr(Mode==14){
                pullback.bind(brick::pullback::F,as_tensor(tensor_kinematics.get(brick::hybrid::F)));
                pullback.bind(brick::staged::g,as_tensor(grad)); pullback.bind(S,c.S);
                pullback.evaluate_into({r.E.values.data(),r.B.values.data(),r.G.values.data()});
            }else{
                ex::Tensor<ex::Shape<6,9>> d;
                ex::Tensor<ex::Shape<9,9>> h;
                local.bind(brick::structured::F,as_tensor(tensor_kinematics.get(brick::hybrid::F))); local.bind(S,c.S);
                local.evaluate_into({r.E.values.data(),d.values.data(),h.values.data()});
                brick::structured::pullback(grad,d,h,r.B,r.G);
            }
        } else if constexpr(Mode==16){
            const auto block=compact_block(c,r);
            brick::compact::expand(block,r.G);
        } else if constexpr(Mode==17){
            generic.bind(X,c.X);generic.bind(u,c.u);generic.bind(xi,c.xi);generic.bind(S,c.S);
            generic.evaluate_into_reciprocal({r.E.values.data(),r.B.values.data(),r.G.values.data(),&r.det});
        } else static_assert(Mode>=4 && Mode<=17,"invalid alternative path");
    }
    template<class C,class R> auto compact_block(const C& c,R& r){
        shape.bind(brick::xi,c.xi); shape.evaluate_local<false>();
        tensor_kinematics.bind(brick::X,c.Xe);tensor_kinematics.bind(brick::u,c.ue);
        tensor_kinematics.bind(brick::hybrid::dN,shape.get_unrolled(brick::staged::dN));
        tensor_kinematics.evaluate();
        r.det=tensor_kinematics.get(brick::hybrid::detJ);
        local.bind(brick::structured::F,as_tensor(tensor_kinematics.get(brick::hybrid::F)));
        local.bind(brick::S,c.S);local.evaluate_local<false>();
        r.E=local.get_unrolled(brick::structured::E);
        return brick::compact::pullback_block(tensor_kinematics.get(brick::hybrid::grad),local,r.B);
    }
private:
    template<class C,class G,class R> void run_strain(const C& c,const G& g,R& r) {
        strain.bind(brick::staged::g,g); strain.bind(brick::u,c.u); strain.bind(brick::S,c.S);
        strain.evaluate_local<false>();
        extract(strain,r,brick::staged::E,brick::staged::B,brick::staged::G);
    }
};
template<std::size_t I=0,class Tuple,class F> decltype(auto) dispatch(std::size_t p,Tuple& paths,F&& f) {
    if(p==I) return f(std::get<I>(paths));
    if constexpr(I+1<std::tuple_size_v<Tuple>) return dispatch<I+1>(p,paths,std::forward<F>(f));
    else throw std::logic_error("invalid benchmark path");
}
}
