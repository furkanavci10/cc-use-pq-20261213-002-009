#include "basin/water.hpp"

#include <cmath>
#include <stdexcept>

namespace tank {

State::State(size_t water, size_t machines)
    : height(water), rate(water), bodies(machines) {}

Evolution::Evolution(const Surface& g, const Rig& r)
    : grid(g), rack(r), stage(g.pool().size(), r.units().size()),
      slope(stage), sum(stage), limit(r.stepLimit(g)) {}

State Evolution::start(const std::vector<Mode>& modes) const {
    State start(grid.pool().size(), rack.units().size());
    for (const auto& mode : modes)
        grid.excite(start, mode);
    rack.reset(start);
    return start;
}

void Evolution::derivative(const State& state) {
    grid.wave(state, slope);
    rack.apply(state, slope);
}

static Motion increment(Motion value, const Motion& rate, double scale) {
    value.z += scale * rate.z;
    value.v += scale * rate.v;
    value.electric += scale * rate.electric;
    value.heat += scale * rate.heat;
    value.load += scale * rate.load;
    return value;
}

void Evolution::accumulate(const State& start, double dt, double weight, bool last) {
    for (size_t n = 0; n < start.height.size(); ++n) {
        sum.height[n] += weight * slope.height[n];
        sum.rate[n] += weight * slope.rate[n];
        if (!last) {
            stage.height[n] = start.height[n] + dt * slope.height[n];
            stage.rate[n] = start.rate[n] + dt * slope.rate[n];
        }
    }
    for (size_t i = 0; i < start.bodies.size(); ++i) {
        sum.bodies[i] = increment(sum.bodies[i], slope.bodies[i], weight);
        if (!last)
            stage.bodies[i] = increment(start.bodies[i], slope.bodies[i], dt);
    }
}

void Evolution::advance(State& state, double dt) {
    if (!(dt > 0 && dt <= limit))
        throw std::invalid_argument("step exceeds coupled stability limit " + std::to_string(limit));
    if (state.height.size() != stage.height.size() ||
        state.rate.size() != stage.rate.size() ||
        state.bodies.size() != stage.bodies.size())
        throw std::invalid_argument("incompatible water state");
    sum = state;
    derivative(state);
    accumulate(state, dt / 2, dt / 6, false);
    derivative(stage);
    accumulate(state, dt / 2, dt / 3, false);
    derivative(stage);
    accumulate(state, dt, dt / 3, false);
    derivative(stage);
    accumulate(state, 0, dt / 6, true);
    std::swap(state, sum);
}

double Evolution::maxStep() const {
    return limit;
}

} // namespace tank
