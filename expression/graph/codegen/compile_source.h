#pragma once
#include "blocked_emit.h"
namespace fem::tensor_expression::detail {
// Automatically retain matrix products for small graphs. The blocked
// scalar emitter bounds optimizer work for large graphs.
template<class Definition>
ScalarSourceStats compile_source(Definition definition, std::ostream& out,const std::string& name,
                                 bool accumulate=false,Index symmetric_output=invalid_node,
                                 bool external=false) {
    auto program=lower_scalar_offline(definition,true);
    if(!accumulate && symmetric_output==invalid_node && external
        && program.graph.nodes().size()>8192) {
        if(!program.graph.matrices().empty())
            program=lower_scalar_offline(definition,false);
        return emit_blocked_scalar_cpp(out,program,name);
    }
    return emit_scalar_cpp(out,program,name,accumulate,symmetric_output,external);
}
}
