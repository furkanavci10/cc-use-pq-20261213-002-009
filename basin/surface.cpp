#include "basin/water.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace tank {

size_t Pool::size() const {
    return size_t(nx + 1) * (ny + 1);
}

void Pool::check() const {
    if (nx < 8 || ny < 8 || nx > 512 || ny > 512)
        throw std::invalid_argument("pool subdivisions outside 8..512");
    for (double value : {length, width, speed}) {
        if (!(value >= 0.01 && value <= 10000))
            throw std::invalid_argument("invalid tank dimensions or wave speed");
    }
}

double Patch::read(const Field& field) const {
    double value = 0;
    for (size_t k = 0; k < nodes.size(); ++k)
        value += weights[k] * field.at(nodes[k]);
    return value;
}

Surface::Row Surface::stencil(int i, int last, size_t stride) {
    auto mirror = [=](int p) {
        if (p < 0)
            return size_t(-p) * stride;
        if (p > last)
            return size_t(2 * last - p) * stride;
        return size_t(p) * stride;
    };
    return {{mirror(i - 2), mirror(i - 1), mirror(i + 1), mirror(i + 2)}};
}

Surface::Surface(Pool p) : spec(p) {
    p.check();
    dx = p.length / p.nx;
    dy = p.width / p.ny;
    for (int i = 0; i <= p.nx; ++i)
        across.push_back(stencil(i, p.nx, 1));
    for (int j = 0; j <= p.ny; ++j)
        along.push_back(stencil(j, p.ny, p.nx + 1));
    volume.reserve(p.size());
    for (int j = 0; j <= p.ny; ++j) {
        double depth = (j == 0 || j == p.ny) ? dy * 0.5 : dy;
        for (int i = 0; i <= p.nx; ++i) {
            double span = (i == 0 || i == p.nx) ? dx * 0.5 : dx;
            volume.push_back(span * depth);
        }
    }
}

const Pool& Surface::pool() const {
    return spec;
}

size_t Surface::node(int i, int j) const {
    if (i < 0 || i > spec.nx || j < 0 || j > spec.ny)
        throw std::out_of_range("water node");
    return size_t(j) * (spec.nx + 1) + i;
}

double Surface::mass(size_t n) const {
    return volume.at(n);
}

double Surface::laplace(const Field& f, int i, int j) const {
    size_t center = node(i, j);
    size_t base = center - i;
    const auto& x = across[i].near;
    const auto& y = along[j].near;
    double h = f[center];
    double a = 16 * ((f[base + x[1]] - h) + (f[base + x[2]] - h))
               - (f[base + x[0]] - h) - (f[base + x[3]] - h);
    double b = 16 * ((f[i + y[1]] - h) + (f[i + y[2]] - h))
               - (f[i + y[0]] - h) - (f[i + y[3]] - h);
    return a / (12 * dx * dx) + b / (12 * dy * dy);
}

double Surface::stiffness() const {
    return spec.speed * spec.speed * (16.0 / 3) * (1 / (dx * dx) + 1 / (dy * dy));
}

Patch Surface::locate(Point point) const {
    if (!(point.x >= 0 && point.x <= spec.length &&
          point.y >= 0 && point.y <= spec.width))
        throw std::invalid_argument("position beyond tank");
    int i = std::min(int(point.x / dx), spec.nx - 1);
    int j = std::min(int(point.y / dy), spec.ny - 1);
    double a = std::clamp(point.x / dx - i, 0.0, 1.0);
    double b = std::clamp(point.y / dy - j, 0.0, 1.0);
    if (point.x == spec.length)
        a = 1;
    if (point.y == spec.width)
        b = 1;
    return {{node(i,j), node(i+1,j), node(i,j+1), node(i+1,j+1)},
            {(1-a)*(1-b), a*(1-b), (1-a)*b, a*b}};
}

void Surface::excite(State& state, const Mode& mode) const {
    if (mode.x < 0 || mode.y < 0 || mode.x > spec.nx || mode.y > spec.ny)
        throw std::invalid_argument("mode above grid resolution");
    double pi = std::acos(-1.0);
    Field profile(spec.nx + 1);
    for (int i = 0; i <= spec.nx; ++i)
        profile[i] = std::cos(pi * mode.x * i / spec.nx);
    for (int j = 0; j <= spec.ny; ++j) {
        double factor = std::cos(pi * mode.y * j / spec.ny);
        for (int i = 0; i <= spec.nx; ++i) {
            size_t n = node(i,j);
            double shape = factor * profile[i];
            state.height[n] += mode.height * shape;
            state.rate[n] += mode.rate * shape;
        }
    }
}

void Surface::wave(const State& current, State& slope) const {
    double c2 = spec.speed * spec.speed;
    slope.height = current.rate;
    for (int j = 0; j <= spec.ny; ++j)
        for (int i = 0; i <= spec.nx; ++i)
            slope.rate[node(i,j)] = c2 * laplace(current.height, i, j);
}

} // namespace tank
