#pragma once
#include "element_graph.h"
namespace unified_shell::complete {
inline constexpr auto eas_element=[](Graph& g){return element_graph<true>(g);};
}
