#define FEM_EXPRESSION_GRAPH_ONLY
#include "../../expression/examples/frt_all_ip.h"
#include "../../expression/compiler/graph_diagnostics.h"
#include <iostream>
int benchmark_shell_graphs(){
    namespace ex=fem::expression;
            namespace f=frt_all_ip;
            for(unsigned rewrite=0;rewrite<4;++rewrite){
                ex::inspect_graph(std::cout,"strain_reverse_forward",rewrite,f::strain_inputs,f::strain_outputs);
                ex::inspect_graph(std::cout,"drill_reverse_forward",rewrite,f::drill_inputs,f::drill_outputs);
                ex::inspect_graph(std::cout,"strain_forward_forward",rewrite,f::strain_inputs,ex::outputs(f::E,f::J,ex::hessian(ex::dot(f::S,f::E),f::q)));
                ex::inspect_graph(std::cout,"drill_forward_forward",rewrite,f::drill_inputs,ex::outputs(f::force,ex::hessian(f::energy,f::q)));
                ex::inspect_graph(std::cout,"strain_forward_reverse",rewrite,f::strain_inputs,ex::outputs(f::E,f::J,ex::forward_reverse_hessian(ex::dot(f::S,f::E),f::q)));
                ex::inspect_graph(std::cout,"drill_forward_reverse",rewrite,f::drill_inputs,ex::outputs(f::force,ex::forward_reverse_hessian(f::energy,f::q)));
            }

    return 0;
}
#ifdef FEM_EXPRESSION_GRAPH_STANDALONE
int main(){return benchmark_shell_graphs();}
#endif
