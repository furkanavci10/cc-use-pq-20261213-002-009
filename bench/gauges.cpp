#include "bench/bench.hpp"

#include <cmath>
#include <stdexcept>

namespace tank {

double Match::bias() const {
    return count ? sum / count : 0;
}

double Match::rms() const {
    return count ? std::sqrt(squares / count) : 0;
}

void Match::include(const Pair& item) {
    double residual = item.predicted - item.measured;
    ++count;
    sum += residual;
    squares += residual * residual;
    if (worstTick < 0 || std::abs(residual) > peak) {
        peak = std::abs(residual);
        worstTick = item.tick;
    }
}

Gauges::Gauges(const Surface& surface, const Sheet& sheet) : stations(sheet.stations) {
    for (const auto& station : stations) {
        index.emplace(station.name, probes.size());
        probes.push_back(surface.locate(station.at));
        Match item;
        item.name = station.name;
        matches.push_back(item);
    }
    resolve(sheet.readings);
}

void Gauges::resolve(const std::vector<Reading>& readings) {
    using Version = std::tuple<int, size_t, int>;
    std::map<Version, std::optional<double>> versions;
    for (const Reading& item : readings) {
        auto found = index.find(item.name);
        if (found == index.end())
            throw std::invalid_argument("unknown gauge " + item.name);
        size_t position = found->second;
        Version key{item.tick, position, item.revision};
        auto stored = versions.emplace(key, item.value);
        if (!stored.second && stored.first->second != item.value)
            throw std::invalid_argument("conflicting revision " + item.name);
        Key slot{item.tick, position};
        auto latest = effective.find(slot);
        if (latest == effective.end() || latest->second.revision < item.revision)
            effective.insert_or_assign(slot, item);
    }
}

void Gauges::observe(int tick, const State& s) {
    if (tick != previous + 1)
        throw std::logic_error("nonconsecutive gauge clock");
    previous = tick;
    auto cursor = effective.lower_bound({tick, 0});
    while (cursor != effective.end() && cursor->first.first == tick) {
        size_t i = cursor->first.second;
        const Reading& r = cursor->second;
        if (!r.value) {
            ++matches[i].withdrawn;
        } else {
            Pair item{r.name, tick, r.revision, probes[i].read(s.height), *r.value};
            matches[i].include(item);
            pairs.push_back(item);
        }
        ++cursor;
    }
}

Field Gauges::heights(const State& s) const {
    Field output;
    for (const Patch& probe : probes)
        output.push_back(probe.read(s.height));
    return output;
}

std::vector<Match> Gauges::results() const {
    auto report = matches;
    for (size_t i = 0; i < stations.size(); ++i) {
        auto& item = report[i];
        const auto& rule = stations[i];
        if (item.count < rule.minimum)
            item.status = "MISSING";
        else if (item.peak > rule.peak && item.rms() > rule.rms)
            item.status = "BOTH";
        else if (item.peak > rule.peak)
            item.status = "PEAK";
        else if (item.rms() > rule.rms)
            item.status = "RMS";
        else
            item.status = "OK";
    }
    return report;
}

const std::vector<Pair>& Gauges::comparisons() const {
    return pairs;
}

} // namespace tank
