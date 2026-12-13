#include "bench/bench.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <istream>
#include <sstream>
#include <stdexcept>

namespace tank {
namespace {

class Line {
    std::istringstream parts;
public:
    explicit Line(const std::string& text) : parts(text.substr(0, text.find('#'))) {}

    std::string head() {
        std::string token;
        parts >> token;
        return token;
    }

    std::string take() {
        auto token = head();
        if (token.empty())
            throw std::invalid_argument("missing column");
        return token;
    }

    int integer() {
        auto s = take();
        int value;
        auto result = std::from_chars(s.data(), s.data() + s.size(), value);
        if (result.ec != std::errc() || result.ptr != s.data() + s.size())
            throw std::invalid_argument("invalid integer " + s);
        return value;
    }

    double number() {
        auto s = take();
        double value;
        auto result = std::from_chars(s.data(), s.data() + s.size(), value);
        if (result.ec != std::errc() || result.ptr != s.data() + s.size() ||
            !std::isfinite(value) || std::abs(value) > 1e8)
            throw std::invalid_argument("invalid decimal " + s);
        return value;
    }

    Point point() {
        return {number(), number()};
    }

    std::string name() {
        auto s = take();
        const char* alphabet = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz_-";
        if (s.size() > 32 || s.find_first_not_of(alphabet) != std::string::npos)
            throw std::invalid_argument("invalid identifier " + s);
        return s;
    }

    void end() {
        if (!head().empty())
            throw std::invalid_argument("unexpected column");
    }
};

class Reader {
    bool pool = false;
    bool clock = false;
    Sheet sheet;

    void machine(Line& line) {
        Float f;
        f.name = line.name();
        f.site = line.point();
        f.mass = line.number();
        f.spring = line.number();
        f.drag = line.number();
        f.pto = line.number();
        f.stroke = line.number();
        f.grace = line.number();
        f.watts = line.number();
        f.initial = line.number();
        f.speed = line.number();
        sheet.machines.push_back(f);
    }

    void observation(Line& line, bool withdraw) {
        Reading value;
        value.name = line.name();
        value.tick = line.integer();
        value.revision = line.integer();
        if (!withdraw)
            value.value = line.number();
        sheet.readings.push_back(value);
    }

public:
    void row(Line& line) {
        auto kind = line.head();
        if (kind.empty())
            return;
        if (kind == "pool") {
            if (pool)
                throw std::invalid_argument("duplicate pool");
            pool = true;
            sheet.pool = {line.integer(), line.integer(),
                          line.number(), line.number(), line.number()};
        } else if (kind == "clock") {
            if (clock)
                throw std::invalid_argument("duplicate clock");
            clock = true;
            sheet.time = {line.number(), line.integer(), line.integer(), line.number()};
        } else if (kind == "wave") {
            sheet.modes.push_back({line.integer(), line.integer(), line.number(), line.number()});
        } else if (kind == "float") {
            machine(line);
        } else if (kind == "window") {
            sheet.windows.push_back({line.name(), line.integer(), line.integer()});
        } else if (kind == "gauge") {
            sheet.stations.push_back({line.name(), line.point(), line.integer(),
                                      line.number(), line.number()});
        } else if (kind == "read" || kind == "drop") {
            observation(line, kind == "drop");
        } else {
            throw std::invalid_argument("unknown record " + kind);
        }
        line.end();
    }

    Sheet finish() {
        if (!pool || !clock)
            throw std::invalid_argument("pool and clock required");
        std::sort(sheet.windows.begin(), sheet.windows.end(),
                  [](const Window& a, const Window& b) { return a.first < b.first; });
        sheet.validate();
        return std::move(sheet);
    }
};

} // namespace

Sheet parse(std::istream& source) {
    Reader input;
    std::string text;
    size_t line = 0;
    while (std::getline(source, text)) {
        ++line;
        if (line > 60000 || text.size() > 1024)
            throw std::invalid_argument("sheet size limit");
        Line row(text);
        try {
            input.row(row);
        } catch (const std::invalid_argument& e) {
            throw std::invalid_argument("row " + std::to_string(line) + ": " + e.what());
        }
    }
    if (source.bad() || !source.eof())
        throw std::runtime_error("sheet read failed");
    return input.finish();
}

static void unique(std::set<std::string>& ids, const std::string& name) {
    if (!ids.insert(name).second)
        throw std::invalid_argument("duplicate name " + name);
}

void Sheet::validate() const {
    pool.check();
    if (!(time.dt >= 1e-10 && time.steps > 0 && time.steps <= 200000 &&
          time.stride > 0 && time.tolerance >= 1e-14 && time.tolerance <= 0.1))
        throw std::invalid_argument("invalid clock settings");
    if (modes.size() > 24 || machines.size() > 64 || stations.size() > 128 ||
        windows.size() > 128 || readings.size() > 50000)
        throw std::invalid_argument("too many entries");
    if (machines.empty() != windows.empty())
        throw std::invalid_argument("machines and windows must be given together");
    size_t frames = (time.steps - 1) / time.stride + 2;
    if (frames * (1 + machines.size() + modes.size() + stations.size()) > 200000 ||
        size_t(time.steps) * pool.size() > 150000000 ||
        frames * pool.size() * modes.size() > 160000000 ||
        machines.size() * time.steps > 400000)
        throw std::invalid_argument("trial exceeds work budget");
    std::set<std::pair<int,int>> shapes;
    for (const Mode& m : modes) {
        if (m.x < 0 || m.x > pool.nx || m.y < 0 || m.y > pool.ny)
            throw std::invalid_argument("unresolved mode");
        if (!shapes.emplace(m.x, m.y).second)
            throw std::invalid_argument("duplicate wave");
    }
    std::set<std::string> ids;
    int end = 0;
    for (const auto& w : windows) {
        unique(ids, w.name);
        if (w.first < end || w.first >= w.last || w.last > time.steps)
            throw std::invalid_argument("invalid or overlapping window " + w.name);
        end = w.last;
    }
    for (const auto& f : machines) {
        unique(ids, f.name);
        if (f.mass < 1e-8 || f.stroke <= 0 || f.grace < 0 || f.watts < 0)
            throw std::invalid_argument("invalid machine rating " + f.name);
    }
    for (const auto& station : stations) {
        unique(ids, station.name);
        if (station.minimum < 1 || station.minimum > time.steps + 1 ||
            station.rms < 0 || station.peak < 0)
            throw std::invalid_argument("invalid gauge criteria " + station.name);
    }
    for (const auto& r : readings)
        if (r.tick < 0 || r.tick > time.steps || r.revision < 1)
            throw std::invalid_argument("invalid reading stamp " + r.name);
}

} // namespace tank
