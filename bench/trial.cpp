#include "bench/bench.hpp"

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace tank {

Trial::Trial(Sheet plan) : sheet(std::move(plan)) {
    sheet.validate();
}

void Trial::sample(int tick, const State& s, const Energy& e, const Gauges& gauges,
                   const Spectrum& spectrum, Result& result) const {
    if (tick != sheet.time.steps && tick % sheet.time.stride != 0)
        return;
    Sample record;
    record.tick = tick;
    record.energy = e;
    record.gauges = gauges.heights(s);
    record.bodies = s.bodies;
    record.spectrum = spectrum.split(s, e);
    result.trace.push_back(std::move(record));
}

Result Trial::run() const {
    Surface surface(sheet.pool);
    Rig rig(surface, sheet.machines);
    Evolution integrator(surface, rig);
    if (sheet.time.dt > integrator.maxStep())
        throw std::invalid_argument("unstable step, limit " + std::to_string(integrator.maxStep()));
    State state = integrator.start(sheet.modes);
    Balance balance(surface, rig, state, sheet.time.tolerance);
    Spectrum spectrum(surface, sheet.modes);
    Gauges gauges(surface, sheet);
    Harvest harvest(sheet);
    FlowMeter meter(rig, state);
    Result result;
    result.stepLimit = integrator.maxStep();
    for (int tick = 0; tick <= sheet.time.steps; ++tick) {
        if (tick > 0)
            integrator.advance(state, sheet.time.dt);
        Energy energy = balance.measure(state);
        try {
            balance.check(energy);
        } catch (const std::runtime_error& e) {
            throw std::runtime_error("tick " + std::to_string(tick) + ": " + e.what());
        }
        meter.record(state);
        harvest.observe(tick, state);
        gauges.observe(tick, state);
        sample(tick, state, energy, gauges, spectrum, result);
    }
    result.transfers = meter.statement();
    result.matches = gauges.results();
    result.comparisons = gauges.comparisons();
    result.deliveries = harvest.results();
    result.worstDrift = balance.deviation();
    result.decide(sheet);
    return result;
}

void Result::decide(const Sheet& sheet) {
    bool missing = false;
    bool suspect = false;
    for (const auto& match : matches) {
        missing |= match.status == "MISSING";
        suspect |= match.status != "OK";
    }
    windows.clear();
    size_t next = 0;
    bool rejected = false;
    for (const Window& w : sheet.windows) {
        Summary summary;
        summary.window = w.name;
        for (const auto& unit : sheet.machines) {
            const Delivery& row = deliveries.at(next++);
            if (row.window != w.name || row.unit != unit.name)
                throw std::logic_error("out-of-order delivery");
            summary.gross += row.energy;
            if (row.low)
                ++summary.low;
            if (row.unsafe)
                ++summary.unsafe;
            if (row.ok() && !suspect) {
                summary.qualified += row.energy;
                ++summary.accepted;
            }
            rejected |= !row.ok();
        }
        windows.push_back(summary);
    }
    if (missing)
        verdict = "INCOMPLETE";
    else if (suspect)
        verdict = "REMEASURE";
    else if (rejected)
        verdict = "DERATE";
    else if (sheet.machines.empty())
        verdict = "REFERENCE";
    else if (sheet.stations.empty())
        verdict = "SIMULATION";
    else
        verdict = "QUALIFIED";
    if (sheet.stations.empty())
        for (auto& item : windows) {
            item.qualified = 0;
            item.accepted = 0;
        }
}

} // namespace tank
