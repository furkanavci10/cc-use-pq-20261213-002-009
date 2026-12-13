#include "bench/bench.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace tank {
namespace {

Field cosine(int order, int cells) {
    Field values;
    for (int i = 0; i <= cells; ++i)
        values.push_back(std::cos(std::acos(-1.0) * i * order / cells));
    return values;
}

double symbol(int order, int cells, double length) {
    double half = std::sin(std::acos(-1.0) * order / (2 * cells));
    double inv = cells / length;
    return 4 * half * half * inv * inv * (1 + half * half / 3);
}

} // namespace

Spectrum::Basis Spectrum::shape(const Mode& mode) const {
    const Pool& p = grid.pool();
    Basis item;
    item.mode = mode;
    item.x = cosine(mode.x, p.nx);
    item.y = cosine(mode.y, p.ny);
    double mx = (mode.x == 0 || mode.x == p.nx) ? 1 : 0.5;
    double my = (mode.y == 0 || mode.y == p.ny) ? 1 : 0.5;
    item.norm = p.length * p.width * mx * my;
    double sx = symbol(mode.x, p.nx, p.length);
    double sy = symbol(mode.y, p.ny, p.width);
    item.omega2 = p.speed * p.speed * (sx + sy);
    return item;
}

Spectrum::Spectrum(const Surface& surface, const std::vector<Mode>& modes) : grid(surface) {
    for (const Mode& mode : modes)
        list.push_back(shape(mode));
}

Component Spectrum::project(const Basis& b, const State& s) const {
    long double h = 0;
    long double v = 0;
    const Pool& p = grid.pool();
    for (int j = 0; j <= p.ny; ++j) {
        for (int i = 0; i <= p.nx; ++i) {
            size_t n = grid.node(i,j);
            double w = b.x[i] * b.y[j] * grid.mass(n);
            h += w * s.height[n];
            v += w * s.rate[n];
        }
    }
    double z = h / b.norm;
    double speed = v / b.norm;
    double energy = 0.5 * b.norm * (speed * speed + b.omega2 * z * z);
    return {b.mode.x, b.mode.y, z, speed, energy};
}

Band Spectrum::split(const State& s, const Energy& e) const {
    Band output;
    double total = e.kinetic + e.elastic;
    double covered = 0;
    for (const Basis& b : list) {
        auto value = project(b, s);
        covered += value.joules;
        output.modes.push_back(value);
    }
    if (covered - total > 1e-9 * std::max(1.0, total))
        throw std::runtime_error("modal energy exceeds field");
    output.residual = std::max(0.0, total - covered);
    return output;
}

} // namespace tank
