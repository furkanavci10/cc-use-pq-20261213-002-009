#include "basin/water.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace tank {

Rig::Rig(const Surface& water, std::vector<Float> units) : floats(std::move(units)) {
    Field rowSum(water.pool().size());
    for (const Float& unit : floats) {
        if (!(unit.mass > 0 && unit.spring >= 0 && unit.drag >= 0 && unit.pto >= 0))
            throw std::invalid_argument("invalid float mechanics: " + unit.name);
        Mount mount{water.locate(unit.site), {}};
        for (size_t k = 0; k < 4; ++k) {
            size_t n = mount.patch.nodes[k];
            mount.spread[k] = mount.patch.weights[k] / water.mass(n);
            rowSum[n] += 2 * unit.drag * mount.spread[k];
        }
        mounts.push_back(mount);
        fastest = std::max(fastest, unit.spring / unit.mass);
        friction = std::max(friction, (2 * unit.drag + unit.pto) / unit.mass);
    }
    for (double rate : rowSum)
        friction = std::max(friction, rate);
}

const std::vector<Float>& Rig::units() const {
    return floats;
}

double Rig::stepLimit(const Surface& grid) const {
    double frequency = std::sqrt(std::max(grid.stiffness(), fastest));
    return 0.8 / (frequency + friction);
}

void Rig::reset(State& s) const {
    for (size_t i = 0; i < floats.size(); ++i) {
        s.bodies.at(i) = {};
        s.bodies[i].z = floats[i].initial;
        s.bodies[i].v = floats[i].speed;
    }
}

double Rig::localRate(size_t i, const State& s) const {
    return mounts.at(i).patch.read(s.rate);
}

void Rig::apply(const State& current, State& slope) const {
    for (size_t i = 0; i < floats.size(); ++i) {
        const Float& unit = floats[i];
        const Motion& m = current.bodies[i];
        Motion& d = slope.bodies[i];
        double slip = localRate(i, current) - m.v;
        double force = unit.drag * slip;
        d.z = m.v;
        d.v = (force - unit.spring * m.z - unit.pto * m.v) / unit.mass;
        d.heat = force * slip;
        d.electric = unit.pto * m.v * m.v;
        d.load = force * m.v;
        const Mount& mount = mounts[i];
        for (size_t k = 0; k < 4; ++k) {
            size_t n = mount.patch.nodes[k];
            slope.rate[n] -= force * mount.spread[k];
        }
    }
}

} // namespace tank
