#pragma once
#include "element_graph.h"
namespace unified_shell::complete {
inline constexpr auto eas_local=[](Graph& g){return element_graph<true,true>(g);};
}
