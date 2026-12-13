#include "tests/check.hpp"

Sheet clocked() {
    Sheet plan;
    plan.pool = {8,8,8,8,1};
    plan.time = {1,5,2,1e-6};
    plan.windows = {{"A",0,2},{"B",2,5}};
    plan.machines = {device()};
    return plan;
}

void touches() {
    Sheet plan = clocked();
    Harvest h(plan);
    State s(0,1);
    double z[] = {0,2,2,1,2,0};
    for (int t = 0; t <= 5; ++t) {
        s.bodies[0].z = z[t];
        s.bodies[0].electric = t < 3 ? t : 2;
        h.observe(t,s);
    }
    const auto& rows = h.results();
    require(rows.size() == 2, "adjacent windows");
    const Delivery& a = rows[0];
    const Delivery& b = rows[1];
    near(a.energy, 2);
    near(a.power, 1);
    require(!a.low && a.unsafe, "inclusive watts");
    near(a.longest, 1.5);
    near(a.firstUnsafe, 1);
    require(a.events.size() == 1, "through tick");
    require(b.events.size() == 2, "touching threshold ends event");
    near(b.events[0].start, 2);
    near(b.events[0].end, 3);
    near(b.events[1].start, 3);
    near(b.exposure, 2.5);
    near(b.longest, 1.5);
    near(b.energy, 0);
    require(b.unsafe && b.low, "coincident faults");
}

void reversal() {
    Sheet plan = clocked();
    plan.windows = {{"reverse",1,2}};
    Harvest h(plan);
    State s(0,1);
    h.observe(0,s);
    s.bodies[0].z = -2;
    h.observe(1,s);
    s.bodies[0].z = 2;
    h.observe(2,s);
    const auto& row = h.results()[0];
    require(row.events.size() == 2, "two stops");
    require(row.events[0].side == -1, "negative first");
    require(row.events[1].side == 1, "positive last");
    near(row.events[0].end, 1.25);
    near(row.events[1].start, 1.75);
    near(row.longest, 0.25);
    near(row.exposure, 0.5);
    require(!row.unsafe, "separate excursions");
}

void grace() {
    Sheet plan = clocked();
    plan.windows = {{"one",0,1}};
    Harvest h(plan);
    State s(0,1);
    rejects<std::logic_error>([&]{ h.results(); }, "unfinished");
    rejects<std::logic_error>([&]{ h.observe(1,s); }, "clock");
    h.observe(0,s);
    s.bodies[0].z = 2;
    h.observe(1,s);
    near(h.results()[0].longest, 0.5);
    require(!h.results()[0].unsafe, "exact grace");
}

void flow() {
    Surface grid({8,8,8,8,1});
    Rig r(grid,{device()});
    State s(0,1);
    FlowMeter meter(r,s);
    for (double work : {1,2,2,1,-2,0}) {
        s.bodies[0].load = work;
        meter.record(s);
    }
    s.bodies[0].z = 2;
    s.bodies[0].electric = 2;
    meter.record(s);
    auto result = meter.statement().at(0);
    near(result.received, 4);
    near(result.returned, 4);
    require(result.reversals == 2, "ignore zero change");
    near(result.storageChange, 2);
    near(result.residual, -4);
    s.bodies[0].electric = 1;
    rejects<std::runtime_error>([&]{ meter.record(s); }, "negative");
}

void gaugeTests() {
    auto sheet = clocked();
    sheet.stations = {{"A",{0,0},2,0.75,0.9},{"B",{8,8},1,0,0}};
    sheet.readings = {{"A",1,2,0.0},{"A",1,1,111.0},
                      {"A",0,1,1.0},{"B",0,1,6.0},
                      {"B",0,2,{}},{"A",1,2,0.0}};
    Surface grid(sheet.pool);
    Gauges gauges(grid,sheet);
    State s(grid.pool().size(),0);
    s.height[0] = 1;
    gauges.observe(0,s);
    gauges.observe(1,s);
    auto scores = gauges.results();
    require(scores[0].count == 2, "observation count");
    near(scores[0].bias(), 0.5);
    near(scores[0].rms(), std::sqrt(0.5));
    require(scores[0].worstTick == 1, "peak tick");
    require(scores[0].status == "PEAK", "peak only");
    require(scores[1].withdrawn == 1, "withdrawn");
    require(scores[1].status == "MISSING", "withdrawn not zero");
    require(gauges.comparisons().size() == 2, "pair cardinality");
    require(gauges.comparisons()[1].revision == 2, "latest revision");
    rejects<std::logic_error>([&]{ gauges.observe(1,s); }, "clock");
    sheet.readings.push_back({"A",1,1,{}});
    rejects<std::invalid_argument>([&]{ Gauges bad(grid,sheet); }, "conflicting");
}

void limits() {
    auto sheet = clocked();
    sheet.stations = {{"a",{1,1},1,0.5,1},{"b",{1,1},1,1,1}};
    sheet.readings = {{"a",0,1,1.0},{"b",0,1,-1.0}};
    Surface grid(sheet.pool);
    Gauges pair(grid,sheet);
    pair.observe(0,State(grid.pool().size(),0));
    require(pair.results()[0].status == "RMS", "rms only");
    require(pair.results()[1].status == "OK", "inclusive bound");
    Match tie;
    tie.include({"X",3,1,1,0});
    tie.include({"X",8,1,-1,0});
    require(tie.worstTick == 3, "first tie");
    near(tie.bias(), 0);
}

int main() {
    touches();
    reversal();
    grace();
    flow();
    gaugeTests();
    limits();
}
