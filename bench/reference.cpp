#include "bench/reference.hpp"
#include "basin/water.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <ostream>
#include <stdexcept>

namespace tank {
namespace {

struct Exact {
    double height = 0;
    double velocity = 0;
};

// Continuous separated solution, independent of the grid's eigenvalues.
Exact analytic(double x, double y, double t) {
    const double pi = std::acos(-1.0);
    const double a = std::cos(3 * pi * x / 4) * std::cos(2 * pi * y / 3);
    const double b = std::cos(pi * y / 3);
    const double w = 1.5 * pi * std::sqrt(9.0 / 16 + 4.0 / 9);
    const double q = 0.5 * pi;
    Exact value;
    value.height = a * 0.12 * std::cos(w * t)
                   + b * 0.04 * std::sin(q * t) / q + 0.01 * t;
    value.velocity = -a * 0.12 * w * std::sin(w * t)
                     + b * 0.04 * std::cos(q * t) + 0.01;
    return value;
}

Error difference(const State& s, int nx, int ny, double seconds) {
    Error result{};
    result.cells = nx;
    long double sum = 0;
    size_t index = 0;
    for (int j = 0; j <= ny; ++j) {
        bool horizontal = j == 0 || j == ny;
        for (int i = 0; i <= nx; ++i) {
            bool vertical = i == 0 || i == nx;
            auto truth = analytic(4.0 * i / nx, 3.0 * j / ny, seconds);
            double dz = std::abs(s.height.at(index) - truth.height);
            double dv = std::abs(s.rate.at(index) - truth.velocity);
            sum += dz * dz;
            if (vertical || horizontal)
                result.wall = std::max(result.wall, dz);
            if (vertical && horizontal)
                result.corner = std::max(result.corner, dz);
            result.velocity = std::max(result.velocity, dv);
            ++index;
        }
    }
    result.rms = std::sqrt(sum / index);
    return result;
}

double order(double coarse, double fine) {
    if (!(coarse > 0 && fine > 0))
        throw std::runtime_error("no measurable convergence");
    return std::log2(coarse / fine);
}

} // namespace

Error reference(int cells) {
    if (cells < 16 || cells > 256 || cells % 4)
        throw std::invalid_argument("reference width must be a multiple of four in 16..256");
    int ny = 3 * cells / 4;
    Surface grid({cells, ny, 4, 3, 1.5});
    Rig empty(grid, {});
    Evolution run(grid, empty);
    State s = run.start({{3,2,0.12,0}, {0,1,0,0.04}, {0,0,0,0.01}});
    Balance balance(grid, empty, s, 1e-5);
    double dt = 0.25 / cells;
    for (int k = 0; k < cells; ++k) {
        run.advance(s, dt);
        balance.check(balance.measure(s));
    }
    Error report = difference(s, cells, ny, 0.25);
    report.drift = balance.deviation();
    return report;
}

void convergence(std::ostream& out) {
    Error last{};
    out << std::setprecision(12);
    for (int cells : {16, 32, 64}) {
        auto now = reference(cells);
        out << "width=" << cells
            << " rms=" << now.rms
            << " wall=" << now.wall
            << " corner=" << now.corner
            << " velocity=" << now.velocity
            << " drift=" << now.drift;
        if (last.cells) {
            double global = order(last.rms, now.rms);
            double boundary = order(last.wall, now.wall);
            out << " order=" << global << " wall_order=" << boundary;
            if (global < 3.8 || boundary < 3.8)
                throw std::runtime_error("low convergence rate");
        }
        out << '\n';
        last = now;
    }
    if (last.rms > 5e-7 || last.wall > 1e-6 || last.velocity > 6e-6)
        throw std::runtime_error("reference accuracy failed");
}

} // namespace tank
