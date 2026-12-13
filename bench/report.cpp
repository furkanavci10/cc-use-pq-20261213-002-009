#include "bench/bench.hpp"

#include <fstream>
#include <iomanip>
#include <ostream>
#include <sstream>
#include <stdexcept>

namespace tank {
namespace {

void water(std::ostream& out, int tick, const Energy& e) {
    out << "energy " << tick
        << " water_kinetic=" << e.kinetic
        << " water_elastic=" << e.elastic
        << " rig=" << e.machine
        << " pto=" << e.delivered
        << " drag=" << e.lost
        << " stored=" << e.storage()
        << " accounted=" << e.accounted() << '\n';
}

void motion(std::ostream& out, int tick, const Float& unit, const Motion& m) {
    out << "motion " << tick << " " << unit.name
        << " z=" << m.z
        << " v=" << m.v
        << " watts=" << unit.pto * m.v * m.v
        << " pto=" << m.electric
        << " slip_loss=" << m.heat
        << " transfer=" << m.load << '\n';
}

void frame(std::ostream& out, const Sheet& s, const Sample& item) {
    water(out, item.tick, item.energy);
    for (size_t i = 0; i < item.gauges.size(); ++i) {
        out << "level " << item.tick << " " << s.stations.at(i).name
            << " height=" << item.gauges[i] << '\n';
    }
    for (size_t i = 0; i < item.bodies.size(); ++i)
        motion(out, item.tick, s.machines.at(i), item.bodies[i]);
    for (const auto& part : item.spectrum.modes) {
        out << "mode " << item.tick << " " << part.x << " " << part.y
            << " height=" << part.height << " rate=" << part.rate
            << " energy=" << part.joules << '\n';
    }
    out << "untracked " << item.tick << " energy=" << item.spectrum.residual << '\n';
}

void compare(std::ostream& out, const Match& m) {
    out << "match " << m.name
        << " count=" << m.count
        << " withdrawn=" << m.withdrawn;
    if (m.count) {
        out << " rms=" << m.rms()
            << " bias=" << m.bias()
            << " peak=" << m.peak
            << " worst_tick=" << m.worstTick;
    }
    out << " status=" << m.status << '\n';
}

void machine(std::ostream& out, const Delivery& row, bool detail) {
    out << "delivery " << row.window << " " << row.unit
        << " joules=" << row.energy << " mean_w=" << row.power
        << " transfer=" << row.work << " slip_loss=" << row.heat
        << " max_abs_z=" << row.maxStroke
        << " episodes=" << row.events.size()
        << " exposure=" << row.exposure << " longest=" << row.longest
        << " unsafe=" << row.unsafe << " low=" << row.low;
    if (row.unsafe)
        out << " trip_time=" << row.firstUnsafe;
    out << '\n';
    if (!detail)
        return;
    for (const auto& event : row.events) {
        out << "excursion " << row.window << " " << row.unit
            << " side=" << event.side
            << " from=" << event.start << " until=" << event.end
            << " peak=" << event.peak << '\n';
    }
}

void summarize(std::ostream& out, const Summary& w) {
    out << "window " << w.window
        << " gross=" << w.gross
        << " qualified=" << w.qualified
        << " accepted=" << w.accepted
        << " unsafe=" << w.unsafe
        << " low=" << w.low << '\n';
}

} // namespace

void write(std::ostream& out, const Sheet& s, const Result& report, bool trace) {
    out << std::setprecision(15);
    out << "tank " << s.pool.nx << " " << s.pool.ny
        << " dt=" << s.time.dt
        << " ticks=" << s.time.steps
        << " dt_max=" << report.stepLimit
        << " drift=" << report.worstDrift << '\n';
    if (trace) {
        for (const Sample& item : report.trace)
            frame(out, s, item);
        for (const Pair& p : report.comparisons) {
            out << "pair " << p.name << " " << p.tick
                << " rev=" << p.revision
                << " model=" << p.predicted
                << " data=" << p.measured
                << " delta=" << p.predicted - p.measured << '\n';
        }
    } else {
        water(out, 0, report.trace.front().energy);
        water(out, s.time.steps, report.trace.back().energy);
    }
    for (const Transfer& flow : report.transfers) {
        out << "flow " << flow.unit
            << " received=" << flow.received
            << " returned=" << flow.returned
            << " reversals=" << flow.reversals
            << " electric=" << flow.electric
            << " heat=" << flow.heat
            << " storage_change=" << flow.storageChange
            << " residual=" << flow.residual << '\n';
    }
    for (const Match& m : report.matches)
        compare(out, m);
    for (const Delivery& row : report.deliveries)
        machine(out, row, trace);
    for (const Summary& w : report.windows)
        summarize(out, w);
    out << "verdict " << report.verdict << '\n';
    out.flush();
    if (!out)
        throw std::runtime_error("report write failed");
}

long peakKiB() {
    std::ifstream status("/proc/self/status");
    std::string line;
    while (std::getline(status, line)) {
        if (line.rfind("VmHWM:", 0) != 0)
            continue;
        std::istringstream data(line.substr(6));
        long amount;
        std::string unit;
        if (data >> amount >> unit && unit == "kB" && amount > 0)
            return amount;
    }
    throw std::runtime_error("VmHWM unavailable");
}

} // namespace tank
