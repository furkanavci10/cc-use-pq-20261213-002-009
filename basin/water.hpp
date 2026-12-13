#pragma once

#include <array>
#include <cstddef>
#include <string>
#include <vector>

namespace tank {

using Field = std::vector<double>;

struct Pool {
    int nx, ny;
    double length, width, speed;
    size_t size() const;
    void check() const;
};

struct Mode {
    int x, y;
    double height, rate;
};

struct Point {
    double x, y;
};

struct Patch {
    std::array<size_t, 4> nodes;
    std::array<double, 4> weights;
    double read(const Field& field) const;
};

struct Float {
    std::string name;
    Point site;
    double mass, spring, drag, pto;
    double stroke, grace, watts;
    double initial, speed;
};

struct Motion {
    double z = 0;
    double v = 0;
    double electric = 0;
    double heat = 0;
    double load = 0;
};

struct State {
    Field height, rate;
    std::vector<Motion> bodies;
    State(size_t water, size_t machines);
};

class Surface {
    Pool spec;
    double dx, dy;
    std::vector<double> volume;
    struct Row {
        std::array<size_t, 4> near;
    };
    std::vector<Row> across, along;
    static Row stencil(int i, int last, size_t stride);
public:
    explicit Surface(Pool);
    const Pool& pool() const;
    size_t node(int i, int j) const;
    double mass(size_t n) const;
    double laplace(const Field&, int i, int j) const;
    double stiffness() const;
    Patch locate(Point) const;
    void excite(State&, const Mode&) const;
    void wave(const State& current, State& slope) const;
};

class Rig {
    struct Mount {
        Patch patch;
        std::array<double, 4> spread;
    };
    std::vector<Mount> mounts;
    std::vector<Float> floats;
    double fastest = 0;
    double friction = 0;
public:
    Rig(const Surface&, std::vector<Float>);
    const std::vector<Float>& units() const;
    void apply(const State& current, State& slope) const;
    void reset(State&) const;
    double stepLimit(const Surface&) const;
    double localRate(size_t i, const State&) const;
};

class Evolution {
    const Surface& grid;
    const Rig& rack;
    State stage, slope, sum;
    double limit;
    void derivative(const State&);
    void accumulate(const State&, double dt, double weight, bool last);
public:
    Evolution(const Surface&, const Rig&);
    State start(const std::vector<Mode>&) const;
    void advance(State&, double dt);
    double maxStep() const;
};

struct Energy {
    double kinetic = 0;
    double elastic = 0;
    double machine = 0;
    double delivered = 0;
    double lost = 0;
    double storage() const;
    double accounted() const;
};

class Balance {
    const Surface& grid;
    const Rig& rack;
    double initial;
    double tolerance;
    double worst = 0;
    double previous = 0;
public:
    Balance(const Surface&, const Rig&, const State&, double tolerance);
    Energy measure(const State&) const;
    void check(const Energy&);
    double deviation() const;
};

} // namespace tank
