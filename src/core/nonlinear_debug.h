#pragma once

#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <utility>

namespace fem::nonlinear_debug {

inline bool enabled() {
    static const bool active = [] {
        const char* value = std::getenv("FEMASTER_NL_DEBUG");
        return value && value[0] != '\0' && value[0] != '0';
    }();
    return active;
}

// Bypass the normal logger, which is deliberately disabled during assembly.
template<class... Args>
void log(Args&&... args) {
    if (!enabled()) return;
    std::ostringstream line;
    line << std::scientific << std::setprecision(9) << "[NLDBG] ";
    (line << ... << std::forward<Args>(args));
    std::cerr << line.str() << '\n';
}

} // namespace fem::nonlinear_debug
