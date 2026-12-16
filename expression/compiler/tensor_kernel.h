#pragma once
#include "kernel.h"
#include "../nodes/tensor_derivative.h"
#include <bit>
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
template<class S> struct Children<Zero<S>>{using type=List<>;};
template<class S,Index I> struct Children<structured_detail::Basis<S,I>>{using type=List<>;};
template<class A,Index I> struct Children<Component<A,I>>{using type=List<A>;};
template<class A,class S> struct Children<Reshape<A,S>>{using type=List<A>;};
template<class... A> struct Children<Stack<A...>>{using type=List<A...>;};
template<Index Axis,class A,class B> struct Children<Concat<Axis,A,B>>{using type=List<A,B>;};
template<Index I,Index J,class A> struct Children<SwapAxes<I,J,A>>{using type=List<A>;};
template<class A> struct Children<Symmetric<A>>{using type=List<A>;};
template<class A> struct Children<Diagonal<A>>{using type=List<A>;};
template<class A,class B> struct Children<Outer<A,B>>{using type=List<A,B>;};
template<Index I,Index N,class A> struct Children<Slice<I,N,A>>{using type=List<A>;};
template<class A,class B> struct Children<Dot<A,B>>{using type=List<A,B>;};
template<class A,class B> struct Children<Cross<A,B>>{using type=List<A,B>;};
template<detail::Op O,class A> struct Children<RotationScalar<O,A>>{using type=List<A>;};
template<class T,class A> struct Children<Rotate<T,A>>{using type=List<decltype(rodrigues(T{},A{}))>;};
template<class S,class VS,class... C> struct Children<structured_detail::Columns<S,VS,C...>>{using type=List<C...>;};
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
template<class S,Index Rank=S::rank> struct ValueType {using type=Tensor<S>;};
template<class S> struct ValueType<S,0> {using type=double;};
template<class S> struct ValueType<S,1> {using type=Eigen::Matrix<double,S::dims[0],1>;};
template<class S> struct ValueType<S,2> {using type=Eigen::Matrix<double,S::dims[0],S::dims[1]>;};
template<class T> using Value=typename ValueType<typename T::shape>::type;
template<class T> struct Slot { Value<T> value{}; bool valid=false; };
template<class T,class X> decltype(auto) flat(X& x,Index i){
    using S=typename T::shape;
    if constexpr(S::rank==0)return (x);
    else if constexpr(S::rank==1)return x(i);
    else if constexpr(S::rank==2)return x(i/S::dims[1],i%S::dims[1]);
    else return x[i];
}
template<class T,class K,class F> void fill(K& k,F f){
    auto& out=k.template value<T>();
    for(Index i=0;i<T::size;++i)flat<T>(out,i)=f(i);
}
template<class T> struct Dependencies;
template<class... A> constexpr std::uint64_t child_dependencies(List<A...>){return (std::uint64_t{0}|...|Dependencies<A>::value);}
template<class T> struct Dependencies{static constexpr auto value=child_dependencies(typename Children<T>::type{});};
template<Index I,class S> struct Dependencies<Variable<I,S>>{static constexpr auto value=std::uint64_t{1}<<I;};
template<class L> struct Count;
template<class... A> struct Count<List<A...>>:std::integral_constant<Index,sizeof...(A)>{};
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
    if constexpr(T::shape::rank>2) fill<T>(k,[&](Index i){return apply(flat<A>(a,A::shape::rank==0?0:i),flat<B>(b,B::shape::rank==0?0:i));});
    else if constexpr(T::shape::rank==0) out=apply(a,b);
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
template<class S> struct Eval<Zero<S>>{template<class K> static void run(K& k){fill<Zero<S>>(k,[](Index){return 0.;});}};
template<class S,Index I> struct Eval<structured_detail::Basis<S,I>>{template<class K> static void run(K& k){fill<structured_detail::Basis<S,I>>(k,[](Index j){return double(j==I);});}};
template<class A,Index I> struct Eval<Component<A,I>>{template<class K> static void run(K& k){k.template value<Component<A,I>>()=flat<A>(k.template value<A>(),I);}};
template<class A,class S> struct Eval<Reshape<A,S>>{template<class K> static void run(K& k){fill<Reshape<A,S>>(k,[&](Index i){return flat<A>(k.template value<A>(),i);});}};
template<class... A> struct Eval<Stack<A...>>{template<class K> static void run(K& k){
    auto& o=k.template value<Stack<A...>>();Index i=0;((o(i++)=k.template value<A>()),...);
}};
template<Index Axis,class A,class B> struct Eval<Concat<Axis,A,B>>{template<class K> static void run(K& k){
    using T=Concat<Axis,A,B>;using S=typename T::shape;
    constexpr Index inner=[] {Index n=1;for(Index i=Axis+1;i<S::rank;++i)n*=S::dims[i];return n;}();
    constexpr Index an=A::shape::dims[Axis]*inner,bn=B::shape::dims[Axis]*inner;
    fill<T>(k,[&](Index i){const Index row=i/(an+bn),j=i%(an+bn);
        return j<an?flat<A>(k.template value<A>(),row*an+j):flat<B>(k.template value<B>(),row*bn+j-an);});
}};
template<Index I,Index J,class A> struct Eval<SwapAxes<I,J,A>>{template<class K> static void run(K& k){
    using T=SwapAxes<I,J,A>;using S=typename T::shape;
    fill<T>(k,[&](Index t){std::array<Index,S::rank> ix{};
        for(Index d=S::rank;d-->0;){ix[d]=t%S::dims[d];t/=S::dims[d];}
        auto tmp=ix[I];ix[I]=ix[J];ix[J]=tmp;Index src=0;
        for(Index d=0;d<S::rank;++d)src=src*A::shape::dims[d]+ix[d];
        return flat<A>(k.template value<A>(),src);});
}};
template<class A> struct Eval<Symmetric<A>>{template<class K> static void run(K& k){
    constexpr Index n=A::shape::dims[0];
    fill<Symmetric<A>>(k,[&](Index i){Index a=i/n,b=i%n;return flat<A>(k.template value<A>(),a<=b?i:b*n+a);});
}};
template<class A> struct Eval<Diagonal<A>>{template<class K> static void run(K& k){k.template value<Diagonal<A>>()=k.template value<A>().asDiagonal();}};
template<class A,class B> struct Eval<Outer<A,B>>{template<class K> static void run(K& k){k.template value<Outer<A,B>>().noalias()=k.template value<A>()*k.template value<B>().transpose();}};
template<Index I,Index N,class A> struct Eval<Slice<I,N,A>>{template<class K> static void run(K& k){fill<Slice<I,N,A>>(k,[&](Index j){return flat<A>(k.template value<A>(),I+j);});}};
template<class A,class B> struct Eval<Dot<A,B>>{template<class K> static void run(K& k){
    double s=0;for(Index i=0;i<A::size;++i)s+=flat<A>(k.template value<A>(),i)*flat<B>(k.template value<B>(),i);k.template value<Dot<A,B>>()=s;
}};
template<class A,class B> struct Eval<Cross<A,B>>{template<class K> static void run(K& k){k.template value<Cross<A,B>>()=k.template value<A>().cross(k.template value<B>());}};
template<detail::Op O,class A> struct Eval<RotationScalar<O,A>>{template<class K> static void run(K& k){k.template value<RotationScalar<O,A>>()=detail::rotation_scalar(O,k.template value<A>());}};
template<class T,class A> struct Eval<Rotate<T,A>>{template<class K> static void run(K& k){k.template value<Rotate<T,A>>()=k.template value<decltype(rodrigues(T{},A{}))>();}};
template<class S,class VS,class... C> struct Eval<structured_detail::Columns<S,VS,C...>>{template<class K> static void run(K& k){
    using T=structured_detail::Columns<S,VS,C...>;auto& o=k.template value<T>();Index j=0;
    auto put=[&]<class A>(){for(Index i=0;i<S::size;++i)flat<T>(o,i*VS::size+j)=flat<A>(k.template value<A>(),i);++j;};
    (put.template operator()<C>(),...);
}};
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
        auto& slot=std::get<tensor_detail::Slot<T>>(storage_);
        if(!slot.valid){
            tensor_detail::Eval<T>::run(*this);slot.valid=true;++last_nodes_;
        }
    }
    template<class... T> void run(tensor_detail::List<T...>) {(run_node<T>(),...);}
    template<class... T> void invalidate(std::uint64_t bit,tensor_detail::List<T...>){
        auto clear=[&]<class A>(){if(tensor_detail::Dependencies<A>::value&bit)std::get<tensor_detail::Slot<A>>(storage_).valid=false;};
        (clear.template operator()<T>(),...);
    }
    Index last_nodes_=0;
    template<class T,class Read> void bind_impl(Read read){
        static_assert((std::same_as<T,V>||...));
        auto& dst=value<T>();constexpr auto bit=std::uint64_t{1}<<T::id;
        bool changed=!(bound_&bit);
        for(Index i=0;i<T::size;++i){
            const double x=read(i);auto& y=tensor_detail::flat<T>(dst,i);
            if(!changed&&std::bit_cast<std::uint64_t>(x)!=std::bit_cast<std::uint64_t>(double(y)))changed=true;
            y=x;
        }
        if(changed){invalidate(bit,Nodes{});valid_=false;}
        std::get<tensor_detail::Slot<T>>(storage_).valid=true;
        bound_|=bit;
    }
    std::uint64_t bound_{};
    bool valid_{};
    static constexpr std::uint64_t required=(std::uint64_t{0}|...|(std::uint64_t{1}<<V::id));
public:
    template<class T> auto& value() {return std::get<tensor_detail::Slot<T>>(storage_).value;}
    template<class T> const auto& value() const {return std::get<tensor_detail::Slot<T>>(storage_).value;}
    static constexpr Index graph_nodes=tensor_detail::Count<Nodes>::value;
    Index last_nodes()const{return last_nodes_;}
    template<class T,class S> void bind(T,const Tensor<S>& x) {
        static_assert(std::same_as<S,typename T::shape>);
        bind_impl<T>([&](Index i){return x[i];});
    }
    template<class T,class D> void bind(T,const Eigen::MatrixBase<D>& x) {
        static_assert(T::shape::rank==1||T::shape::rank==2);
        constexpr Index cols=T::shape::size/T::shape::dims[0];
        if(x.rows()!=T::shape::dims[0]||x.cols()!=cols)throw std::logic_error("tensor input shape mismatch");
        bind_impl<T>([&](Index i){return x(i/cols,i%cols);});
    }
    void evaluate() {
        last_nodes_=0;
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
