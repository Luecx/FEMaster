#pragma once
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <utility>

namespace fem::tensor_expression {
using Index=std::size_t;
template<Index... D> struct Shape {
    static_assert(((D>0)&&...));
    static constexpr Index rank=sizeof...(D),size=(Index{1}*...*D);
    static constexpr std::array<Index,rank> dims{D...};
};
template<class A,class B> struct AppendShape;
template<Index... A,Index... B> struct AppendShape<Shape<A...>,Shape<B...>>{using type=Shape<A...,B...>;};
template<class A,class B> using append_shape=typename AppendShape<A,B>::type;
template<class S> struct Tensor {
    using shape=S;
    std::array<double,S::size> values{};
    constexpr double& operator[](Index i){return values[i];}
    constexpr double operator[](Index i)const{return values[i];}
    template<class... I> requires(sizeof...(I)==S::rank)
    constexpr double& operator()(I... i){return values[index(i...)];}
    template<class... I> requires(sizeof...(I)==S::rank)
    constexpr double operator()(I... i)const{return values[index(i...)];}
private:
    template<class... I> static constexpr Index index(I... i){
        std::array<Index,S::rank> ix{Index(i)...};Index k=0;
        for(Index d=0;d<S::rank;++d)k=k*S::dims[d]+ix[d];return k;
    }
};
template<class... T> struct List {};
template<class T> concept Expr=requires {typename T::shape;typename T::children;};
template<class S,class... C> struct Node {using shape=S;using children=List<C...>;static constexpr Index size=S::size;};
template<class F,class V> constexpr auto derivative(F,V);
template<Index I,class S> struct Variable:Node<S>{
    static constexpr Index id=I;
    template<class V> static constexpr auto diff(V);
};
template<Index I,class S> constexpr auto variable(){return Variable<I,S>{};}
template<class S> struct Zero:Node<S>{
    static constexpr auto eval(){return Tensor<S>{};}
    template<class V> static constexpr auto diff(V){return Zero<append_shape<S,typename V::shape>>{};}
};
template<class S> constexpr auto zero(){return Zero<S>{};}
template<class S> struct UnitDerivative:Node<append_shape<S,S>>{
    using O=append_shape<S,S>;
    static constexpr auto eval(){Tensor<O> out;for(Index i=0;i<S::size;++i)out[i*S::size+i]=1;return out;}
    template<class V> static constexpr auto diff(V){return zero<append_shape<O,typename V::shape>>();}
};
template<Index I,class S> template<class V> constexpr auto Variable<I,S>::diff(V){
    if constexpr(I==V::id){static_assert(std::same_as<S,typename V::shape>);return UnitDerivative<S>{};}
    else return zero<append_shape<S,typename V::shape>>();
}
template<long N,long D=1> struct Constant:Node<Shape<>>{
    static_assert(D!=0);
    static constexpr auto eval(){return Tensor<Shape<>>{{double(N)/double(D)}};}
    template<class V> static constexpr auto diff(V){return zero<typename V::shape>();}
};
template<long N,long D=1> constexpr auto constant(){if constexpr(N==0)return zero<Shape<>>();else return Constant<N,D>{};}
template<class T> inline constexpr bool is_zero=false;
template<class S> inline constexpr bool is_zero<Zero<S>> = true;
template<class A,class B> struct Add:Node<typename A::shape,A,B>{
    using S=typename A::shape;
    static_assert(std::same_as<S,typename B::shape>);
    static constexpr auto eval(const Tensor<S>& a,const Tensor<S>& b){Tensor<S> out;for(Index i=0;i<S::size;++i)out[i]=a[i]+b[i];return out;}
    template<class V> static constexpr auto diff(V v){return derivative(A{},v)+derivative(B{},v);}
};
template<Expr A,Expr B> constexpr auto operator+(A a,B b){
    static_assert(std::same_as<typename A::shape,typename B::shape>,"addition requires equal shape");
    if constexpr(is_zero<A>)return b;else if constexpr(is_zero<B>)return a;else return Add<A,B>{};
}
template<class A> struct Negate:Node<typename A::shape,A>{
    using S=typename A::shape;
    static constexpr auto eval(const Tensor<S>& a){Tensor<S> out;for(Index i=0;i<S::size;++i)out[i]=-a[i];return out;}
    template<class V> static constexpr auto diff(V v){return -derivative(A{},v);}
};
template<Expr A> constexpr auto operator-(A a){if constexpr(is_zero<A>)return a;else return Negate<A>{};}
template<Expr A,Expr B> constexpr auto operator-(A a,B b){
    static_assert(std::same_as<typename A::shape,typename B::shape>);
    if constexpr(std::same_as<A,B>)return zero<typename A::shape>();else return a+(-b);
}
// A bilinear map is one tensor node. Its derivative adds trailing axes.
// Axis mask describes which operand owns each appended differentiation
// dimension. Base shapes never change. The output retains chronological axes.
template<class Op,class A,class B,class Axes,class Mask> struct Bilinear;
template<class Op,class A,class B,class Axes=Shape<>,class Mask=Shape<>> constexpr auto bilinear(A,B);
template<class Op,class A,class B,Index... D,Index... M>
struct Bilinear<Op,A,B,Shape<D...>,Shape<M...>>:Node<append_shape<typename Op::output,Shape<D...>>,A,B>{
    static_assert(sizeof...(D)==sizeof...(M)&&((M==1||M==2)&&...));
    using S=append_shape<typename Op::output,Shape<D...>>;
    using AS=typename A::shape;using BS=typename B::shape;
    static constexpr std::array<Index,sizeof...(D)> dims{D...},mask{M...};
    static constexpr Index lanes=Shape<D...>::size;
    static constexpr Index left=[] {Index n=1;for(Index k=0;k<dims.size();++k)if(mask[k]==1)n*=dims[k];return n;}();
    static constexpr Index right=[] {Index n=1;for(Index k=0;k<dims.size();++k)if(mask[k]==2)n*=dims[k];return n;}();
    static_assert(AS::size==Op::lhs::size*left&&BS::size==Op::rhs::size*right);
    static constexpr auto eval(const Tensor<AS>& a,const Tensor<BS>& b){
        Tensor<S> out;
        for(Index lane=0;lane<lanes;++lane){
            std::array<Index,sizeof...(D)> ix{};Index t=lane;
            for(Index k=dims.size();k-->0;){ix[k]=t%dims[k];t/=dims[k];}
            Index l=0,r=0;
            for(Index k=0;k<dims.size();++k){if(mask[k]==1)l=l*dims[k]+ix[k];else r=r*dims[k]+ix[k];}
            Op::apply([&](Index i){return a[i*left+l];},[&](Index i){return b[i*right+r];},
                      [&](Index i,double x){out[i*lanes+lane]=x;});
        }
        return out;
    }
    template<class V,Index... I> static constexpr auto diff_impl(V v,std::index_sequence<I...>){
        using New=append_shape<Shape<D...>,typename V::shape>;
        using LM=Shape<M...,(I*0+1)...>;using RM=Shape<M...,(I*0+2)...>;
        return bilinear<Op,decltype(derivative(A{},v)),B,New,LM>(derivative(A{},v),B{})
             + bilinear<Op,A,decltype(derivative(B{},v)),New,RM>(A{},derivative(B{},v));
    }
    template<class V> static constexpr auto diff(V v){return diff_impl(v,std::make_index_sequence<V::shape::rank>{});}
};
template<class Op,class A,class B,class Axes,class Mask>
constexpr auto bilinear(A,B){
    if constexpr(is_zero<A>||is_zero<B>)return zero<append_shape<typename Op::output,Axes>>();
    else return Bilinear<Op,A,B,Axes,Mask>{};
}
template<class A,class B> struct HadamardOp{
    using lhs=A;using rhs=B;
    static_assert(A::rank==0||B::rank==0||std::same_as<A,B>);
    using output=std::conditional_t<A::rank==0,B,A>;
    template<class L,class R,class W> static constexpr void apply(L l,R r,W w){
        for(Index i=0;i<output::size;++i)w(i,l(A::rank==0?0:i)*r(B::rank==0?0:i));
    }
};
template<Expr A,Expr B> constexpr auto hadamard(A a,B b){return bilinear<HadamardOp<typename A::shape,typename B::shape>>(a,b);}
template<class A,class B> struct MatMulOp{
    using lhs=A;using rhs=B;
    static_assert(A::rank==2&&(B::rank==1||B::rank==2));
    static_assert(A::dims[1]==B::dims[0]);
    static constexpr Index m=A::dims[0],n=A::dims[1],p=B::size/n;
    using output=std::conditional_t<B::rank==1,Shape<m>,Shape<m,p>>;
    template<class L,class R,class W> static constexpr void apply(L l,R r,W w){
        for(Index i=0;i<m;++i)for(Index j=0;j<p;++j){double x=0;for(Index k=0;k<n;++k)x+=l(i*n+k)*r(k*p+j);w(i*p+j,x);}
    }
};
template<Expr A,Expr B> constexpr auto operator*(A a,B b){
    if constexpr(A::shape::rank==0||B::shape::rank==0)return hadamard(a,b);
    else return bilinear<MatMulOp<typename A::shape,typename B::shape>>(a,b);
}
template<class S> struct DotOp{
    using lhs=S;using rhs=S;using output=Shape<>;
    template<class L,class R,class W> static constexpr void apply(L l,R r,W w){
        double x=0;for(Index i=0;i<S::size;++i)x+=l(i)*r(i);w(0,x);
    }
};
template<Expr A,Expr B> constexpr auto dot(A a,B b){static_assert(std::same_as<typename A::shape,typename B::shape>);return bilinear<DotOp<typename A::shape>>(a,b);}
template<class A,class B> struct OuterOp{
    using lhs=A;using rhs=B;using output=append_shape<A,B>;
    template<class L,class R,class W> static constexpr void apply(L l,R r,W w){for(Index i=0;i<A::size;++i)for(Index j=0;j<B::size;++j)w(i*B::size+j,l(i)*r(j));}
};
template<Expr A,Expr B> constexpr auto outer(A a,B b){return bilinear<OuterOp<typename A::shape,typename B::shape>>(a,b);}
template<class A> struct Reciprocal:Node<Shape<>,A>{
    static_assert(A::shape::rank==0);
    static auto eval(const Tensor<Shape<>>& a){return Tensor<Shape<>>{{1/a[0]}};}
    template<class V> static constexpr auto diff(V v){
        return -(Reciprocal{}*Reciprocal{})*derivative(A{},v);
    }
};
template<Expr A,Expr B> constexpr auto operator/(A a,B){return a*Reciprocal<B>{};}
// Scalar functions are rank-zero tensor nodes; the chain rule is shared.
enum class Function {sin,cos,exp,sqrt,sinc2,cosc2};
template<Function F,Index Order,class A> struct Unary:Node<Shape<>,A>{
    static_assert(A::shape::rank==0);
    static double value(double x){
        if constexpr(F==Function::sin){switch(Order%4){case 0:return std::sin(x);case 1:return std::cos(x);case 2:return -std::sin(x);default:return -std::cos(x);}}
        if constexpr(F==Function::cos){switch(Order%4){case 0:return std::cos(x);case 1:return -std::sin(x);case 2:return -std::cos(x);default:return std::sin(x);}}
        if constexpr(F==Function::exp)return std::exp(x);
        if constexpr(F==Function::sqrt){double c=1;for(Index i=0;i<Order;++i)c*=0.5-double(i);return c*std::pow(x,0.5-double(Order));}
        if constexpr(F==Function::sinc2||F==Function::cosc2){
            static_assert(Order<=2,"SO(3) supports derivatives through order two");
            constexpr bool a=F==Function::sinc2;
            if(x<0.25){
                double term=1;const int offset=a?1:2;
                for(Index k=2;k<=2*Order+offset;++k)term/=k;
                if constexpr(Order==1)term=-term;
                if constexpr(Order==2)term*=2;
                double sum=term;
                for(Index n=Order;n<Order+10;++n){term*= -x*double(n+1)/(double(n+1-Order)*double(2*n+offset+1)*double(2*n+offset+2));sum+=term;}
                return sum;
            }
            const double r=std::sqrt(x),s=std::sin(r),c=std::cos(r);
            if constexpr(a){
                if constexpr(Order==0)return s/r;
                if constexpr(Order==1)return (r*c-s)/(2*x*r);
                return (-x*s-3*r*c+3*s)/(4*x*x*r);
            }else{
                if constexpr(Order==0)return (1-c)/x;
                if constexpr(Order==1)return (0.5*r*s+c-1)/(x*x);
                return (x*c-5*r*s-8*c+8)/(4*x*x*x);
            }
        }
        return 0;
    }
    static auto eval(const Tensor<Shape<>>& a){return Tensor<Shape<>>{{value(a[0])}};}
    template<class V> static constexpr auto diff(V v){
        using D=decltype(derivative(A{},v));
        if constexpr(is_zero<D>)return zero<typename V::shape>();
        else return Unary<F,Order+1,A>{}*D{};
    }
};
template<Expr A> constexpr auto sin(A){return Unary<Function::sin,0,A>{};}
template<Expr A> constexpr auto cos(A){return Unary<Function::cos,0,A>{};}
template<Expr A> constexpr auto exp(A){return Unary<Function::exp,0,A>{};}
template<Expr A> constexpr auto sqrt(A){return Unary<Function::sqrt,0,A>{};}
struct CrossOp{
    using lhs=Shape<3>;using rhs=Shape<3>;using output=Shape<3>;
    template<class L,class R,class W> static constexpr void apply(L l,R r,W w){
        w(0,l(1)*r(2)-l(2)*r(1));w(1,l(2)*r(0)-l(0)*r(2));w(2,l(0)*r(1)-l(1)*r(0));
    }
};
template<Expr A,Expr B> constexpr auto cross(A a,B b){static_assert(std::same_as<typename A::shape,Shape<3>>&&std::same_as<typename B::shape,Shape<3>>);return bilinear<CrossOp>(a,b);}
template<Expr T,Expr V> constexpr auto rotate(T t,V v){
    const auto tt=dot(t,t);const auto a=Unary<Function::sinc2,0,decltype(dot(t,t))>{};
    const auto b=Unary<Function::cosc2,0,decltype(dot(t,t))>{};
    const auto w=cross(t,v);return v+a*w+b*cross(t,w);
}
// Linear index maps express all copy-based structural operations. On
// differentiation the original map is unchanged; trailing axes are copied.
template<class Map,class A,class Tail=Shape<>> struct Copy:Node<append_shape<typename Map::output,Tail>,A>{
    using S=append_shape<typename Map::output,Tail>;
    using AS=typename A::shape;
    static_assert(AS::size==Map::input::size*Tail::size);
    static constexpr auto eval(const Tensor<AS>& a){
        Tensor<S> out;for(Index i=0;i<Map::output::size;++i){
            auto j=Map::source(i);
            if(j<Map::input::size)for(Index k=0;k<Tail::size;++k)out[i*Tail::size+k]=a[j*Tail::size+k];
        }return out;
    }
    template<class V> static constexpr auto diff(V v){
        using T=append_shape<Tail,typename V::shape>;using DA=decltype(derivative(A{},v));
        if constexpr(is_zero<DA>)return zero<append_shape<typename Map::output,T>>();
        else return Copy<Map,DA,T>{};
    }
};
template<class A,class B> struct ReshapeMap{
    using input=A;using output=B;static_assert(A::size==B::size);
    static constexpr Index source(Index i){return i;}
};
template<class S,Expr A> constexpr auto reshape(A){
    static_assert(S::size==A::size);
    if constexpr(is_zero<A>)return zero<S>();else if constexpr(std::same_as<S,typename A::shape>)return A{};
    else return Copy<ReshapeMap<typename A::shape,S>,A>{};
}
template<class S,Index Start,Index Count> struct SliceMap{
    using input=S;using output=Shape<Count>;static_assert(Start+Count<=S::size);
    static constexpr Index source(Index i){return Start+i;}
};
template<Index Start,Index Count,Expr A> constexpr auto slice(A){
    if constexpr(is_zero<A>)return zero<Shape<Count>>();else return Copy<SliceMap<typename A::shape,Start,Count>,A>{};
}
template<Index I,Expr A> constexpr auto at(A a){return reshape<Shape<>>(slice<I,1>(a));}
template<class S,Index I,Index J> struct SwapMap{
    static_assert(I<S::rank&&J<S::rank);
    using input=S;
    template<Index... K> static auto shape(std::index_sequence<K...>)->Shape<S::dims[K==I?J:K==J?I:K]...>;
    using output=decltype(shape(std::make_index_sequence<S::rank>{}));
    static constexpr Index source(Index k){
        std::array<Index,S::rank> ix{};
        for(Index d=S::rank;d-->0;){ix[d]=k%output::dims[d];k/=output::dims[d];}
        auto t=ix[I];ix[I]=ix[J];ix[J]=t;Index j=0;
        for(Index d=0;d<S::rank;++d)j=j*S::dims[d]+ix[d];return j;
    }
};
template<Index I,Index J,Expr A> constexpr auto swap_axes(A){using M=SwapMap<typename A::shape,I,J>;if constexpr(is_zero<A>)return zero<typename M::output>();else return Copy<M,A>{};}
template<Expr A> constexpr auto transpose(A a){static_assert(A::shape::rank==2);return swap_axes<0,1>(a);}
template<class S> struct DiagonalMap{
    static_assert(S::rank==1);using input=S;using output=Shape<S::size,S::size>;
    static constexpr Index source(Index i){return i/S::size==i%S::size?i/S::size:S::size;}
};
template<Expr A> constexpr auto diagonal(A){using M=DiagonalMap<typename A::shape>;if constexpr(is_zero<A>)return zero<typename M::output>();else return Copy<M,A>{};}
template<class S> struct SymmetricMap{
    static_assert(S::rank==2&&S::dims[0]==S::dims[1]);using input=S;using output=S;
    static constexpr Index n=S::dims[0];
    static constexpr Index source(Index i){return i/n<=i%n?i:(i%n)*n+i/n;}
};
template<Expr A> constexpr auto symmetric(A){if constexpr(is_zero<A>)return A{};else return Copy<SymmetricMap<typename A::shape>,A>{};}
template<Index N> struct Identity:Node<Shape<N,N>>{
    static constexpr auto eval(){Tensor<Shape<N,N>> out;for(Index i=0;i<N;++i)out[i*N+i]=1;return out;}
    template<class V> static constexpr auto diff(V){return zero<append_shape<Shape<N,N>,typename V::shape>>();}
};
template<Index N> constexpr auto identity(){return Identity<N>{};}
template<Index Axis,class A,class B> struct ConcatShape{
    static_assert(A::rank==B::rank&&Axis<A::rank);
    static_assert([]{for(Index i=0;i<A::rank;++i)if(i!=Axis&&A::dims[i]!=B::dims[i])return false;return true;}());
    template<Index... I> static auto shape(std::index_sequence<I...>)->Shape<(I==Axis?A::dims[I]+B::dims[I]:A::dims[I])...>;
    using type=decltype(shape(std::make_index_sequence<A::rank>{}));
};
template<Index Axis,class A,class B> struct Concat:Node<typename ConcatShape<Axis,typename A::shape,typename B::shape>::type,A,B>{
    using AS=typename A::shape;using BS=typename B::shape;using S=typename ConcatShape<Axis,AS,BS>::type;
    static constexpr auto eval(const Tensor<AS>& a,const Tensor<BS>& b){
        constexpr Index inner=[] {Index n=1;for(Index i=Axis+1;i<S::rank;++i)n*=S::dims[i];return n;}();
        constexpr Index an=AS::dims[Axis]*inner,bn=BS::dims[Axis]*inner;Tensor<S> out;
        for(Index i=0;i<S::size;++i){Index row=i/(an+bn),j=i%(an+bn);out[i]=j<an?a[row*an+j]:b[row*bn+j-an];}return out;
    }
    template<class V> static constexpr auto diff(V v){
        using DA=decltype(derivative(A{},v));using DB=decltype(derivative(B{},v));
        if constexpr(is_zero<DA>&&is_zero<DB>)return zero<append_shape<S,typename V::shape>>();
        else return Concat<Axis,DA,DB>{};
    }
};
template<Index Axis,Expr A> constexpr auto concatenate(A a){return a;}
template<Index Axis,Expr A,Expr B,Expr... C> constexpr auto concatenate(A,B,C... c){return concatenate<Axis>(Concat<Axis,A,B>{},c...);}
template<Expr... A> constexpr auto block_row(A... a){return concatenate<1>(a...);}
template<Expr... A> constexpr auto block_matrix(A... a){return concatenate<0>(a...);}
template<Expr... A> constexpr auto stack(A... a){static_assert(((A::shape::rank==0)&&...));return concatenate<0>(reshape<Shape<1>>(a)...);}
// 3x3 inverse is expressed with existing nodes; no separate derivative algorithm.
template<Expr A> constexpr auto adjugate(A a){
    static_assert(std::same_as<typename A::shape,Shape<3,3>>);
    auto m=[&]<Index I,Index J,Index K,Index L>(){return at<I>(a)*at<J>(a)-at<K>(a)*at<L>(a);};
    return reshape<Shape<3,3>>(stack(
        m.template operator()<4,8,5,7>(),m.template operator()<2,7,1,8>(),m.template operator()<1,5,2,4>(),
        m.template operator()<5,6,3,8>(),m.template operator()<0,8,2,6>(),m.template operator()<2,3,0,5>(),
        m.template operator()<3,7,4,6>(),m.template operator()<1,6,0,7>(),m.template operator()<0,4,1,3>()));
}
template<Expr A> constexpr auto determinant(A a){
    const auto adj=adjugate(a);return at<0>(a)*at<0>(adj)+at<1>(a)*at<3>(adj)+at<2>(a)*at<6>(adj);
}
template<Expr A> constexpr auto inverse(A a){return adjugate(a)/determinant(a);}
template<class F,class V> constexpr auto derivative(F,V v){return F::diff(v);}
template<Expr F,class V> constexpr auto jacobian(F f,V v){return reshape<Shape<F::size,V::size>>(derivative(f,v));}
template<Expr F,class V> constexpr auto hessian(F f,V v){static_assert(F::shape::rank==0);return reshape<Shape<V::size,V::size>>(derivative(derivative(f,v),v));}

// One topological traversal, one owned Tensor per distinct expression type.
// No scalar graph, views, runtime dispatch, threads or workspaces.
template<class... V> struct Inputs{};
template<class... E> struct Outputs{};
template<Expr... V> constexpr auto inputs(V...){return Inputs<V...>{};}
template<Expr... E> constexpr auto outputs(E...){return Outputs<E...>{};}
namespace detail {
template<class L,class T> struct Contains;
template<class... A,class T> struct Contains<List<A...>,T>:std::bool_constant<(std::same_as<A,T>||...)>{};
template<class L,class T> struct Push;
template<class... A,class T> struct Push<List<A...>,T>{using type=List<A...,T>;};
template<class L,class T,bool Known=Contains<L,T>::value> struct Visit;
template<class L,class R> struct VisitAll;
template<class L> struct VisitAll<L,List<>>{using type=L;};
template<class L,class T,class... R> struct VisitAll<L,List<T,R...>>{using type=typename VisitAll<typename Visit<L,T>::type,List<R...>>::type;};
template<class L,class T> struct Visit<L,T,true>{using type=L;};
template<class L,class T> struct Visit<L,T,false>{using type=typename Push<typename VisitAll<L,typename T::children>::type,T>::type;};
template<class T> struct Slot{Tensor<typename T::shape> value;};
template<class L> struct Storage;
template<class... T> struct Storage<List<T...>>{using type=std::tuple<Slot<T>...>;static constexpr Index count=sizeof...(T);};
}
template<class I,class O> class Kernel;
template<class... V,class... E> class Kernel<Inputs<V...>,Outputs<E...>>{
    static_assert(sizeof...(E)>0);
    static_assert([]{constexpr std::array<Index,sizeof...(V)> ids{V::id...};for(Index i=0;i<ids.size();++i)for(Index j=0;j<i;++j)if(ids[i]==ids[j])return false;return true;}(),"duplicate variable ID");
    using Nodes=typename detail::VisitAll<List<V...>,List<E...>>::type;
    typename detail::Storage<Nodes>::type storage;
    std::array<bool,sizeof...(V)> bound{};bool valid=false;
    template<class T> auto& value(){return std::get<detail::Slot<T>>(storage).value;}
    template<class T> const auto& value()const{return std::get<detail::Slot<T>>(storage).value;}
    template<class T,class... C> void compute(List<C...>){value<T>()=T::eval(value<C>()...);}
    template<class T> void run(){
        if constexpr(requires{T::id;})static_assert((std::same_as<T,V>||...),"unregistered variable");
        else compute<T>(typename T::children{});
    }
    template<class... T> void evaluate_all(List<T...>){(run<T>(),...);}
public:
    static constexpr Index graph_nodes=detail::Storage<Nodes>::count;
    template<class T> void bind(T,const Tensor<typename T::shape>& x){
        static_assert((std::same_as<T,V>||...));
        value<T>()=x;Index i=0;((bound[i]=bound[i]||std::same_as<T,V>,++i),...);valid=false;
    }
    void evaluate(){for(bool b:bound)if(!b)throw std::logic_error("unbound input");evaluate_all(Nodes{});valid=true;}
    template<class T> const auto& get(T)const{
        static_assert((std::same_as<T,E>||...));if(!valid)throw std::logic_error("evaluate first");return value<T>();
    }
};
template<class... V,class... E> auto compile(Inputs<V...>,Outputs<E...>){return Kernel<Inputs<V...>,Outputs<E...>>{};}
}
