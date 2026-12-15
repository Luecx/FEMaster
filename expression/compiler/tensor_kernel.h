#pragma once
#include "kernel.h"
#include <Eigen/Dense>
namespace fem::expression {
namespace tensor_detail {
template<class... T> struct List {};
template<class L,class T> struct Contains;
template<class... A,class T> struct Contains<List<A...>,T> : std::bool_constant<(std::same_as<A,T>||...)> {};
template<class L,class T> struct Append;
template<class... A,class T> struct Append<List<A...>,T> {using type=List<A...,T>;};
template<class T> struct Children;
template<Index I,class S> struct Children<Variable<I,S>> {using type=List<>;};
template<long N,long D> struct Children<Constant<N,D>> {using type=List<>;};
template<Index N> struct Children<Identity<N>> {using type=List<>;};
template<class A> struct Children<Transpose<A>> {using type=List<A>;};
template<class A> struct Children<Inverse<A>> {using type=List<A>;};
template<class A> struct Children<Determinant<A>> {using type=List<A>;};
template<class A,class B> struct Children<MatMul<A,B>> {using type=List<A,B>;};
template<class A,class B> struct Children<Add<A,B>> {using type=List<A,B>;};
template<class A,class B> struct Children<Subtract<A,B>> {using type=List<A,B>;};
template<class A,class B> struct Children<Multiply<A,B>> {using type=List<A,B>;};
template<class A,class B> struct Children<Divide<A,B>> {using type=List<A,B>;};
template<class Seen,class T,bool Known=Contains<Seen,T>::value> struct Visit;
template<class Seen,class L> struct VisitList;
template<class Seen> struct VisitList<Seen,List<>> {using type=Seen;};
template<class Seen,class T,class... R> struct VisitList<Seen,List<T,R...>> {
    using type=typename VisitList<typename Visit<Seen,T>::type,List<R...>>::type;
};
template<class Seen,class T> struct Visit<Seen,T,true> {using type=Seen;};
template<class Seen,class T> struct Visit<Seen,T,false> {
    using type=typename Append<typename VisitList<Seen,typename Children<T>::type>::type,T>::type;
};
template<class S,Index Rank=S::rank> struct ValueType;
template<class S> struct ValueType<S,0> {using type=double;};
template<class S> struct ValueType<S,1> {using type=Eigen::Matrix<double,S::dims[0],1>;};
template<class S> struct ValueType<S,2> {using type=Eigen::Matrix<double,S::dims[0],S::dims[1]>;};
template<class T> using Value=typename ValueType<typename T::shape>::type;
template<class T> struct Slot { Value<T> value; };
template<class L> struct Storage;
template<class... T> struct Storage<List<T...>> {using type=std::tuple<Slot<T>...>;};
template<class T> struct Eval;
template<Index I,class S> struct Eval<Variable<I,S>> {template<class K> static void run(K&) {}};
template<long N,long D> struct Eval<Constant<N,D>> {template<class K> static void run(K& k) {k.template value<Constant<N,D>>()=double(N)/double(D);}};
template<Index N> struct Eval<Identity<N>> {template<class K> static void run(K& k) {k.template value<Identity<N>>().setIdentity();}};
template<class A> struct Eval<Transpose<A>> {template<class K> static void run(K& k) {k.template value<Transpose<A>>()=k.template value<A>().transpose();}};
template<class A> struct Eval<Inverse<A>> {template<class K> static void run(K& k) {k.template value<Inverse<A>>()=k.template value<A>().inverse();}};
template<class A> struct Eval<Determinant<A>> {template<class K> static void run(K& k) {k.template value<Determinant<A>>()=k.template value<A>().determinant();}};
template<class A,class B> struct Eval<MatMul<A,B>> {template<class K> static void run(K& k) {k.template value<MatMul<A,B>>().noalias()=k.template value<A>()*k.template value<B>();}};
template<class T,class K,class A,class B> void elementwise(K& k) {
    auto& out=k.template value<T>();
    const auto& a=k.template value<A>(); const auto& b=k.template value<B>();
    auto apply=[](const auto& x,const auto& y) {
        if constexpr(std::same_as<T,Add<A,B>>) return x+y;
        else if constexpr(std::same_as<T,Subtract<A,B>>) return x-y;
        else if constexpr(std::same_as<T,Multiply<A,B>>) return x*y;
        else return x/y;
    };
    if constexpr(T::shape::rank==0) out=apply(a,b);
    else if constexpr(A::shape::rank==0) out.array()=apply(a,b.array());
    else if constexpr(B::shape::rank==0) out.array()=apply(a.array(),b);
    else out.array()=apply(a.array(),b.array());
}
#define FEM_EXPR_TENSOR_EVAL(OP) template<class A,class B> struct Eval<OP<A,B>> {template<class K> static void run(K& k) {elementwise<OP<A,B>,K,A,B>(k);}};
FEM_EXPR_TENSOR_EVAL(Add)
FEM_EXPR_TENSOR_EVAL(Subtract)
FEM_EXPR_TENSOR_EVAL(Multiply)
FEM_EXPR_TENSOR_EVAL(Divide)
#undef FEM_EXPR_TENSOR_EVAL
}
template<class I,class O> class TensorKernel;
template<class... V,class... E> class TensorKernel<Inputs<V...>,Outputs<E...>> {
    static_assert(sizeof...(V)>0 && sizeof...(E)>0);
    static_assert((requires { V::id; } && ...),"inputs must be variables");
    static_assert([]{constexpr std::array<Index,sizeof...(V)> ids{V::id...};for(Index i=0;i<ids.size();++i)for(Index j=0;j<i;++j)if(ids[i]==ids[j])return false;return true;}(),"duplicate input ID");
    using Nodes=typename tensor_detail::VisitList<tensor_detail::List<V...>,tensor_detail::List<E...>>::type;
    typename tensor_detail::Storage<Nodes>::type storage_;
    template<class T> void run_node(){
        if constexpr(requires { T::id; })static_assert((std::same_as<T,V>||...),"unregistered variable in tensor expression");
        tensor_detail::Eval<T>::run(*this);
    }
    template<class... T> void run(tensor_detail::List<T...>) {(run_node<T>(),...);}
    std::uint64_t bound_{};
    bool valid_{};
    static constexpr std::uint64_t required=(std::uint64_t{0}|...|(std::uint64_t{1}<<V::id));
public:
    template<class T> auto& value() {return std::get<tensor_detail::Slot<T>>(storage_).value;}
    template<class T> const auto& value() const {return std::get<tensor_detail::Slot<T>>(storage_).value;}
    template<class T,class S> void bind(T,const Tensor<S>& x) {
        static_assert((std::same_as<T,V>||...) && std::same_as<S,typename T::shape>);
        auto& dst=value<T>();
        if constexpr(S::rank==0) dst=x[0];
        else if constexpr(S::rank==1) dst=Eigen::Map<const tensor_detail::Value<T>>(x.values.data());
        else for(Index i=0;i<S::dims[0];++i) for(Index j=0;j<S::dims[1];++j) dst(i,j)=x(i,j);
        bound_|=std::uint64_t{1}<<T::id; valid_=false;
    }
    template<class T,class D> void bind(T,const Eigen::MatrixBase<D>& x) {
        static_assert((std::same_as<T,V>||...) && T::shape::rank!=0);
        static_assert(D::RowsAtCompileTime==T::shape::dims[0] && D::ColsAtCompileTime==(T::shape::rank==1?1:T::shape::dims[1]));
        value<T>()=x; bound_|=std::uint64_t{1}<<T::id; valid_=false;
    }
    void evaluate() {
        if(valid_) return;
        if((bound_&required)!=required) throw std::logic_error("unbound tensor input");
        run(Nodes{}); valid_=true;
    }
    template<class T> const auto& get(T) const {
        static_assert((std::same_as<T,E>||...));
        if(!valid_) throw std::logic_error("tensor output not evaluated");
        return value<T>();
    }
};
template<class... V,class... E> auto compile_tensor(Inputs<V...>,Outputs<E...>) {return TensorKernel<Inputs<V...>,Outputs<E...>>{};}
}
