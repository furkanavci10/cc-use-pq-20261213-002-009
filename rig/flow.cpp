#include "bench/bench.hpp"

#include <cmath>
#include <stdexcept>

namespace tank {
namespace {

double difference(const Float& f, const Motion& start, const Motion& end) {
    double kinetic = 0.5 * f.mass * (end.v - start.v) * (end.v + start.v);
    double spring = 0.5 * f.spring * (end.z - start.z) * (end.z + start.z);
    return kinetic + spring;
}

} // namespace

FlowMeter::FlowMeter(const Rig& rig, const State& start)
    : rack(rig), initial(start.bodies), prior(initial), direction(initial.size()) {
    if (initial.size() != rig.units().size())
        throw std::logic_error("flow channel mismatch");
    for (const auto& unit : rig.units()) {
        Transfer row;
        row.unit = unit.name;
        totals.push_back(row);
    }
}

void FlowMeter::record(const State& s) {
    if (prior.size() != s.bodies.size())
        throw std::logic_error("flow channel count changed");
    for (size_t i = 0; i < totals.size(); ++i) {
        Transfer& channel = totals[i];
        const Motion& now = s.bodies[i];
        const Motion& old = prior[i];
        if (old.electric > now.electric || old.heat > now.heat)
            throw std::runtime_error("negative consumption on " + channel.unit);
        double work = now.load - old.load;
        if (!std::isfinite(work))
            throw std::runtime_error("invalid transfer on " + channel.unit);
        if (work == 0)
            continue;
        int sign = work > 0 ? 1 : -1;
        if (direction[i] && direction[i] != sign)
            ++channel.reversals;
        direction[i] = sign;
        if (work > 0)
            channel.received += work;
        else
            channel.returned -= work;
    }
    prior = s.bodies;
}

std::vector<Transfer> FlowMeter::statement() const {
    auto report = totals;
    for (size_t i = 0; i < report.size(); ++i) {
        auto& row = report[i];
        auto& unit = rack.units()[i];
        row.storageChange = difference(unit, initial[i], prior[i]);
        row.heat = prior[i].heat - initial[i].heat;
        row.electric = prior[i].electric - initial[i].electric;
        row.residual = row.received - row.returned - row.electric - row.storageChange;
    }
    return report;
}

} // namespace tank
