#include "basin/water.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace tank {

double Energy::storage() const {
    return kinetic + elastic + machine;
}

double Energy::accounted() const {
    return storage() + delivered + lost;
}

Balance::Balance(const Surface& g, const Rig& r, const State& s, double tol)
    : grid(g), rack(r), initial(0), tolerance(tol) {
    initial = measure(s).accounted();
    if (!std::isfinite(initial) || initial < 0)
        throw std::runtime_error("invalid starting energy");
}

Energy Balance::measure(const State& s) const {
    Energy total;
    const Pool& p = grid.pool();
    long double kinetic = 0, strain = 0;
    // The constant mode is in the null space. Remove its offset for cancellation.
    double offset = s.height.front();
    for (int j = 0; j <= p.ny; ++j) {
        for (int i = 0; i <= p.nx; ++i) {
            size_t n = grid.node(i,j);
            double weight = grid.mass(n);
            kinetic += weight * s.rate[n] * s.rate[n];
            strain -= weight * (s.height[n] - offset) * grid.laplace(s.height, i, j);
        }
    }
    total.kinetic = 0.5 * kinetic;
    total.elastic = 0.5 * p.speed * p.speed * strain;
    for (size_t i = 0; i < rack.units().size(); ++i) {
        const Float& u = rack.units()[i];
        const Motion& m = s.bodies[i];
        total.machine += 0.5 * (u.mass * m.v * m.v + u.spring * m.z * m.z);
        total.delivered += m.electric;
        total.lost += m.heat;
    }
    return total;
}

void Balance::check(const Energy& now) {
    double amount = now.accounted();
    double error = std::abs(amount - initial) / std::max(initial, 1e-12);
    double consumed = now.delivered + now.lost;
    if (!std::isfinite(amount) || error > tolerance)
        throw std::runtime_error("balance drift outside tolerance");
    if (consumed < previous)
        throw std::runtime_error("dissipation ran backwards");
    previous = consumed;
    worst = std::max(error, worst);
}

double Balance::deviation() const {
    return worst;
}

} // namespace tank
