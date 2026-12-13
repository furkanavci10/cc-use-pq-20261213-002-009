#include "bench/bench.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace tank {

bool Delivery::ok() const {
    return !low && !unsafe;
}

Harvest::Harvest(const Sheet& s) : sheet(s) {}

void Harvest::open(const State& s) {
    active.clear();
    opening = s.bodies;
    for (size_t i = 0; i < opening.size(); ++i) {
        Delivery row;
        row.window = sheet.windows.at(window).name;
        row.unit = sheet.machines.at(i).name;
        row.maxStroke = std::abs(opening[i].z);
        active.push_back(row);
    }
}

// A linear segment may leave one stop and reach the other in the same tick.
static void segment(Delivery& row, double a, double b, int tick,
                    double dt, double limit, int side) {
    double left = side * a;
    double right = side * b;
    if (std::max(left, right) <= limit)
        return;
    double first = (tick - 1) * dt;
    double last = tick * dt;
    if (left <= limit)
        first += dt * ((limit - left) / (right - left));
    if (right <= limit)
        last = (tick - 1) * dt + dt * ((left - limit) / (left - right));
    double peak = std::max(left, right);
    if (!row.events.empty() && left > limit &&
        row.events.back().side == side && row.events.back().end == first) {
        auto& running = row.events.back();
        running.end = last;
        running.peak = std::max(running.peak, peak);
    } else {
        row.events.push_back({side, first, last, peak});
    }
}

void Harvest::track(size_t i, const Motion& state, int tick) {
    auto& row = active[i];
    const auto& unit = sheet.machines[i];
    double a = before[i].z;
    double b = state.z;
    row.maxStroke = std::max(row.maxStroke, std::abs(b));
    int initialSide = a >= 0 ? 1 : -1;
    segment(row, a, b, tick, sheet.time.dt, unit.stroke, initialSide);
    segment(row, a, b, tick, sheet.time.dt, unit.stroke, -initialSide);
}

static void duration(Delivery& row, const Float& unit) {
    for (const auto& event : row.events) {
        double span = event.end - event.start;
        row.exposure += span;
        row.longest = std::max(row.longest, span);
        if (!row.unsafe && span > unit.grace + 1e-12) {
            row.unsafe = true;
            row.firstUnsafe = event.start + unit.grace;
        }
    }
}

void Harvest::finish(const State& s) {
    const auto& range = sheet.windows.at(window);
    double seconds = (range.last - range.first) * sheet.time.dt;
    for (size_t i = 0; i < active.size(); ++i) {
        auto& row = active[i];
        const Motion& last = s.bodies[i];
        const Motion& start = opening[i];
        const Float& unit = sheet.machines[i];
        row.work = last.load - start.load;
        row.energy = last.electric - start.electric;
        row.heat = last.heat - start.heat;
        row.power = row.energy / seconds;
        row.low = row.power < unit.watts;
        duration(row, unit);
        closed.push_back(std::move(row));
    }
    active.clear();
    ++window;
}

void Harvest::observe(int tick, const State& s) {
    if (tick != previous + 1)
        throw std::logic_error("nonconsecutive harvest clock");
    previous = tick;
    if (window == sheet.windows.size())
        return;
    if (!active.empty()) {
        for (size_t i = 0; i < active.size(); ++i)
            track(i, s.bodies.at(i), tick);
        if (sheet.windows[window].last == tick)
            finish(s);
    }
    if (window < sheet.windows.size() && sheet.windows[window].first == tick)
        open(s);
    before = s.bodies;
}

const std::vector<Delivery>& Harvest::results() const {
    if (window != sheet.windows.size())
        throw std::logic_error("unfinished windows");
    return closed;
}

} // namespace tank
