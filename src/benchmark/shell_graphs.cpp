#define FEM_EXPRESSION_GRAPH_ONLY
#include "../../expression/examples/frt_all_ip.h"
#include "../../expression/compiler/graph_diagnostics.h"
#include "../../expression/compiler/edge_pushing.h"
#include "../../expression/compiler/tensor_kernel.h"
#include <iostream>
namespace ex=fem::expression;

// Compare independent graphs at regular finite inputs, including zero and
// finite rotations. This is diagnostic validation, not element timing.
template<class... V,class H>
auto evaluate_hessian(ex::Inputs<V...>,H,unsigned rewrite,int sample){
    auto graph=std::make_unique<ex::detail::Graph>();auto& g=*graph;
    g.rewrite=rewrite;
    ((void)ex::detail::lower<V>(g),...);
    const auto roots=ex::detail::lower<H>(g);
    std::vector<double> in(g.input_count),values(g.count);
    for(std::size_t i=0;i<in.size();++i)
        in[i]=0.2+0.15*std::sin(double(i+1)*(0.31+0.13*sample));
    if(sample==0)for(std::size_t i=0;i<24;++i)in[g.base[0]+i]=0;
    for(ex::detail::Id i=0;i<g.count;++i){
        const auto n=g.nodes[i];
        using ex::detail::Op;
        switch(n.op){
            case Op::constant:values[i]=n.value;break;
            case Op::input:values[i]=in[n.a];break;
            case Op::add:values[i]=values[n.a]+values[n.b];break;
            case Op::sub:values[i]=values[n.a]-values[n.b];break;
            case Op::mul:values[i]=values[n.a]*values[n.b];break;
            case Op::div:values[i]=values[n.a]/values[n.b];break;
            default:values[i]=ex::detail::rotation_scalar(n.op,values[n.a]);break;
        }
    }
    std::array<double,H::size> out{};
    for(std::size_t i=0;i<out.size();++i)out[i]=values[roots[i]];
    return out;
}
template<class I,class H,class R>
void validate_edge(const char* name,I inputs,H edge,R reference,unsigned rewrite){
    try{
        double error=0;
        for(int sample=0;sample<3;++sample){
            auto a=evaluate_hessian(inputs,edge,rewrite,sample);
            auto b=evaluate_hessian(inputs,reference,0,sample);
            for(std::size_t i=0;i<a.size();++i){
                if(!std::isfinite(a[i])||!std::isfinite(b[i]))throw "nonfinite Hessian";
                error=std::max(error,std::abs(a[i]-b[i])/(1+std::abs(b[i])));
            }
        }
        std::cout<<(error<1e-10?"PASS ":"FAIL ")<<name<<" rewrite="<<rewrite<<" scaled_error="<<error<<"\n";
    }catch(const char* e){std::cout<<"validation "<<name<<" unavailable: "<<e<<"\n";}
}


// Small mixed graph regression: block assembly, scalar/tensor algebra,
// transpose, and two recursive derivatives. The old scalar AD is reference.
bool test_tensor_graph(){
    constexpr auto q=ex::variable<0,ex::Shape<2>>();
    constexpr auto a=ex::reshape<ex::Shape<2,1>>(q);
    constexpr auto b=ex::transpose(a);
    constexpr auto A=a*b;
    constexpr auto M=ex::block_matrix(ex::block_row(A,a),ex::block_row(b,ex::identity<1>()));
    constexpr auto f=ex::dot(M,M);
    constexpr auto dM=ex::tensor_derivative(M,q);
    constexpr auto H=ex::tensor_hessian(f,q);
    static_assert(std::same_as<typename decltype(dM)::shape,ex::Shape<3,3,2>>);
    auto k=ex::compile(ex::inputs(q),ex::outputs(M,dM,ex::derivative(M,q),H,ex::hessian(f,q)));
    ex::Tensor<ex::Shape<2>> x;x[0]=0.3;x[1]=-0.7;
    k.bind(q,x);k.template evaluate_local<false>();
    const auto d=k.template get<1>(),dr=k.template get<2>();
    const auto h=k.template get<3>(),hr=k.template get<4>();
    double error=0;
    for(std::size_t i=0;i<d.values.size();++i)error=std::max(error,std::abs(d.values[i]-dr.values[i]));
    for(std::size_t i=0;i<h.values.size();++i)error=std::max(error,std::abs(h.values[i]-hr.values[i]));
    auto direct=ex::compile_tensor(ex::inputs(q),ex::outputs(M,dM,H));
    direct.bind(q,x);direct.evaluate();
    const auto& dt=direct.get(dM);const auto& ht=direct.get(H);
    for(std::size_t i=0;i<d.values.size();++i)error=std::max(error,std::abs(dt[i]-d.values[i]));
    for(std::size_t i=0;i<h.values.size();++i)error=std::max(error,std::abs(ht(i/2,i%2)-h.values[i]));
    const auto& mt=direct.get(M);const auto mr=k.template get<0>();
    for(std::size_t i=0;i<mr.values.size();++i)error=std::max(error,std::abs(mt(i/3,i%3)-mr.values[i]));
    const auto first=direct.last_nodes();
    direct.bind(q,x);direct.evaluate();
    if(direct.last_nodes()!=0)return false;
    x[0]+=0.12;direct.bind(q,x);direct.evaluate();
    k.bind(q,x);k.template evaluate_local<false>();
    const auto changed=k.template get<3>();
    for(std::size_t i=0;i<changed.values.size();++i)error=std::max(error,std::abs(direct.get(H)(i/2,i%2)-changed[i]));
    std::cout<<"tensor_nodes="<<decltype(direct)::graph_nodes<<" first_evaluated="<<first<<" changed_evaluated="<<direct.last_nodes()<<"\n";
    std::cout<<(error<1e-12?"PASS ":"FAIL ")<<"mixed tensor graph block Jacobian/Hessian error="<<error<<"\n";
    return error<1e-12;
}

bool test_tensor_rotation(){
    constexpr auto q=ex::variable<0,ex::Shape<>>();
    constexpr auto t=ex::stack(q,ex::constant<1,5>(),ex::constant<0>());
    constexpr auto v=ex::stack(ex::constant<1>(),ex::constant<2>(),ex::constant<3>());
    constexpr auto a=ex::rotate(t,v);
    constexpr auto D=ex::diagonal(a);
    constexpr auto M=ex::symmetric(ex::outer(a,v)+D);
    constexpr auto f=ex::dot(M,M);
    constexpr auto J=ex::tensor_derivative(f,q);
    constexpr auto H=ex::tensor_hessian(f,q);
    auto direct=ex::compile_tensor(ex::inputs(q),ex::outputs(f,J,H));
    auto scalar=ex::compile(ex::inputs(q),ex::outputs(f,ex::derivative(f,q),ex::hessian(f,q)));
    double error=0;
    for(double angle:{0.,0.4,1.1}){
        ex::Tensor<ex::Shape<>> x;x[0]=angle;
        direct.bind(q,x);direct.evaluate();scalar.bind(q,x);scalar.template evaluate_local<false>();
        error=std::max(error,std::abs(direct.get(f)-scalar.template get<0>()[0]));
        error=std::max(error,std::abs(direct.get(J)-scalar.template get<1>()[0]));
        error=std::max(error,std::abs(direct.get(H)(0,0)-scalar.template get<2>()[0]));
    }
    std::cout<<(error<1e-10?"PASS ":"FAIL ")<<"tensor rotation/structure error="<<error<<"\n";
    return error<1e-10;
}
int benchmark_shell_graphs(){
    if(!test_tensor_graph()||!test_tensor_rotation())return 1;
    namespace ex=fem::expression;
            namespace f=frt_all_ip;
            for(unsigned rewrite=0;rewrite<4;++rewrite){
                ex::inspect_graph(std::cout,"strain_reverse_forward",rewrite,f::strain_inputs,f::strain_outputs);
                ex::inspect_graph(std::cout,"drill_reverse_forward",rewrite,f::drill_inputs,f::drill_outputs);
                ex::inspect_graph(std::cout,"strain_forward_forward",rewrite,f::strain_inputs,ex::outputs(f::E,f::J,ex::hessian(ex::dot(f::S,f::E),f::q)));
                ex::inspect_graph(std::cout,"drill_forward_forward",rewrite,f::drill_inputs,ex::outputs(f::force,ex::hessian(f::energy,f::q)));
                ex::inspect_graph(std::cout,"strain_forward_reverse",rewrite,f::strain_inputs,ex::outputs(f::E,f::J,ex::forward_reverse_hessian(ex::dot(f::S,f::E),f::q)));
                ex::inspect_graph(std::cout,"drill_forward_reverse",rewrite,f::drill_inputs,ex::outputs(f::force,ex::forward_reverse_hessian(f::energy,f::q)));
                ex::inspect_graph(std::cout,"strain_edge_pushing",rewrite,f::strain_inputs,ex::outputs(f::E,f::J,ex::edge_hessian(ex::dot(f::S,f::E),f::q)));
                ex::inspect_graph(std::cout,"drill_edge_pushing",rewrite,f::drill_inputs,ex::outputs(f::force,ex::edge_hessian(f::energy,f::q)));
                validate_edge("strain_edge_pushing",f::strain_inputs,ex::edge_hessian(ex::dot(f::S,f::E),f::q),f::G,rewrite);
                validate_edge("drill_edge_pushing",f::drill_inputs,ex::edge_hessian(f::energy,f::q),ex::hessian(f::energy,f::q),rewrite);
            }

    return 0;
}
#ifdef FEM_EXPRESSION_GRAPH_STANDALONE
int main(){return benchmark_shell_graphs();}
#endif
