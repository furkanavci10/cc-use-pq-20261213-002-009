#pragma once
#include <iosfwd>

namespace tank {
struct Error {
    int cells;
    double rms;
    double wall;
    double velocity;
    double corner;
    double drift;
};

Error reference(int cells);
void convergence(std::ostream&);
} // namespace tank
