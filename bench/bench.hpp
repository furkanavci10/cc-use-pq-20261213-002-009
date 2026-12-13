#pragma once

#include "basin/water.hpp"

#include <iosfwd>
#include <map>
#include <optional>
#include <set>
#include <tuple>

namespace tank {

struct Clock {
    double dt;
    int steps;
    int stride;
    double tolerance;
};

struct Window {
    std::string name;
    int first, last;
};

struct Station {
    std::string name;
    Point at;
    int minimum;
    double rms, peak;
};

struct Reading {
    std::string name;
    int tick, revision;
    std::optional<double> value;
};

struct Sheet {
    Pool pool{};
    Clock time{};
    std::vector<Float> machines;
    std::vector<Mode> modes;
    std::vector<Window> windows;
    std::vector<Station> stations;
    std::vector<Reading> readings;
    void validate() const;
};

Sheet parse(std::istream&);

struct Pair {
    std::string name;
    int tick;
    int revision;
    double predicted;
    double measured;
};

struct Match {
    std::string name;
    int count = 0;
    int withdrawn = 0;
    double sum = 0;
    double squares = 0;
    double peak = 0;
    int worstTick = -1;
    std::string status;
    void include(const Pair&);
    double bias() const;
    double rms() const;
};

class Gauges {
    using Key = std::pair<int, size_t>;
    std::map<Key, Reading> effective;
    std::vector<Station> stations;
    std::vector<Patch> probes;
    std::map<std::string, size_t> index;
    std::vector<Match> matches;
    std::vector<Pair> pairs;
    int previous = -1;
    void resolve(const std::vector<Reading>&);
public:
    Gauges(const Surface&, const Sheet&);
    void observe(int tick, const State&);
    Field heights(const State&) const;
    std::vector<Match> results() const;
    const std::vector<Pair>& comparisons() const;
};

struct Excursion {
    int side;
    double start;
    double end;
    double peak;
};

struct Delivery {
    std::string unit, window;
    double energy = 0;
    double heat = 0;
    double work = 0;
    double power = 0;
    double maxStroke = 0;
    double longest = 0;
    double exposure = 0;
    double firstUnsafe = -1;
    bool low = false;
    bool unsafe = false;
    std::vector<Excursion> events;
    bool ok() const;
};

class Harvest {
    const Sheet& sheet;
    int previous = -1;
    size_t window = 0;
    std::vector<Delivery> closed;
    std::vector<Delivery> active;
    std::vector<Motion> opening;
    std::vector<Motion> before;
    void open(const State&);
    void finish(const State&);
    void track(size_t i, const Motion&, int tick);
public:
    explicit Harvest(const Sheet&);
    void observe(int tick, const State&);
    const std::vector<Delivery>& results() const;
};

struct Component {
    int x, y;
    double height, rate, joules;
};

struct Band {
    std::vector<Component> modes;
    double residual;
};

class Spectrum {
    struct Basis {
        Mode mode;
        Field x, y;
        double norm, omega2;
    };
    const Surface& grid;
    std::vector<Basis> list;
    Basis shape(const Mode&) const;
    Component project(const Basis&, const State&) const;
public:
    Spectrum(const Surface&, const std::vector<Mode>&);
    Band split(const State&, const Energy&) const;
};

struct Sample {
    int tick;
    Energy energy;
    Field gauges;
    std::vector<Motion> bodies;
    Band spectrum;
};

struct Summary {
    std::string window;
    double gross = 0;
    double qualified = 0;
    int accepted = 0;
    int unsafe = 0;
    int low = 0;
};

struct Transfer {
    std::string unit;
    double received = 0;
    double returned = 0;
    double electric = 0;
    double heat = 0;
    double storageChange = 0;
    double residual = 0;
    int reversals = 0;
};

class FlowMeter {
    const Rig& rack;
    std::vector<Motion> initial, prior;
    std::vector<int> direction;
    std::vector<Transfer> totals;
public:
    FlowMeter(const Rig&, const State&);
    void record(const State&);
    std::vector<Transfer> statement() const;
};

struct Result {
    std::vector<Transfer> transfers;
    std::vector<Sample> trace;
    std::vector<Pair> comparisons;
    std::vector<Match> matches;
    std::vector<Delivery> deliveries;
    std::vector<Summary> windows;
    double worstDrift = 0;
    double stepLimit = 0;
    std::string verdict;
    void decide(const Sheet&);
};

class Trial {
    Sheet sheet;
    void sample(int, const State&, const Energy&, const Gauges&,
                const Spectrum&, Result&) const;
public:
    explicit Trial(Sheet);
    Result run() const;
};

void write(std::ostream&, const Sheet&, const Result&, bool trace);
long peakKiB();

} // namespace tank
