#include "tests/check.hpp"
#include <fstream>

Sheet load(const std::string& name) {
    std::ifstream input("sheets/" + name + ".tank");
    require(bool(input), "fixture " + name);
    return parse(input);
}

void corrections() {
    auto before = Trial(load("recheck")).run();
    require(before.verdict == "REMEASURE", "suspect reference");
    require(before.matches.at(0).status == "BOTH", "two limits exceeded");
    near(before.windows.at(0).qualified, 0);
    require(before.windows.at(0).gross > 0, "preserve raw generation");
    auto plan = load("buoys");
    auto after = Trial(plan).run();
    require(after.verdict == "QUALIFIED", "revision restores generation");
    require(after.matches.at(0).count == 3, "one pair per time");
    require(after.matches.at(0).withdrawn == 1, "drop before read");
    require(after.comparisons.back().revision == 3, "latest selected");
    for (size_t n = 0; n < 2; ++n) {
        near(after.windows[n].gross, before.windows[n].gross);
        near(after.windows[n].qualified, before.windows[n].gross);
        require(after.windows[n].accepted == 2, "both credited");
    }
    plan.readings.push_back({"Pier",200,4,{}});
    auto missing = Trial(plan).run();
    require(missing.verdict == "INCOMPLETE", "late cancellation");
    near(missing.windows.back().qualified, 0);
    near(missing.windows.back().gross, after.windows.back().gross);
}

void coupling() {
    auto free = load("buoys");
    auto attached = Trial(free).run();
    for (auto& machine : free.machines)
        machine.drag = 0;
    auto isolated = Trial(free).run();
    require(isolated.verdict == "DERATE", "below floor");
    near(isolated.windows.back().gross, 0);
    const auto& end = attached.trace.back();
    require(end.spectrum.residual > 0.001, "new modes");
    near(isolated.trace.back().spectrum.residual, 0);
    double change = end.gauges[0] - isolated.trace.back().gauges[0];
    require(std::abs(change) > 1e-6, "back reaction reaches wall");
    near(end.energy.accounted(), attached.trace.front().energy.accounted(), 1e-9);
    near(end.energy.delivered, attached.windows[0].gross + attached.windows[1].gross);
    for (const auto& item : attached.transfers) {
        near(item.residual, 0, 1e-9);
        require(item.heat > 0, "drag losses");
    }
    near(end.energy.delivered, 0.00029813149348, 1e-10);
}

void cornerTrip() {
    auto plan = load("corner");
    auto tripped = Trial(plan).run();
    const auto& row = tripped.deliveries.at(0);
    require(row.unsafe && !row.low, "trip only");
    near(row.firstUnsafe, 0.02);
    near(row.longest, 0.3068661, 1e-6);
    near(tripped.windows[0].qualified, 0);
    plan.machines.front().grace = 0.4;
    auto accepted = Trial(plan).run();
    require(accepted.verdict == "QUALIFIED", "longer permitted exposure");
    near(accepted.windows[0].qualified, row.energy);
    near(accepted.trace.back().energy.lost, tripped.trace.back().energy.lost);
}

void frequency() {
    auto plan = load("buoys");
    plan.time.stride = 301;
    auto sparse = Trial(plan).run();
    require(sparse.trace.size() == 3, "include final");
    require(sparse.trace.back().tick == 400, "final tick");
    require(sparse.matches.at(0).count == 3, "observe all ticks");
    std::ostringstream out;
    write(out,plan,sparse,true);
    auto data = out.str();
    require(data.find("pair Pier 200 rev=3") != std::string::npos, "revision audit");
    require(data.find("level 200") == std::string::npos, "decimated");
    require(data.find("motion 400 Reed") != std::string::npos, "final device");
    require(data.find("verdict QUALIFIED") != std::string::npos, "final decision");
    std::ostringstream plain;
    write(plain,plan,sparse,false);
    require(plain.str().find("pair ") == std::string::npos, "summary hides detail");
    require(plain.str().find("flow Amber") != std::string::npos, "signed flow");
}

void inputErrors() {
    const std::string header = "pool 8 8 8 8 1\nclock .01 10 2 .001\n";
    auto bad = [&](std::string row, std::string message) {
        std::istringstream input(header + row);
        rejects<std::invalid_argument>([&]{ Trial(parse(input)).run(); }, message);
    };
    bad("pool 8 8 8 8 1", "duplicate");
    bad("clock .1 1 1 1", "duplicate");
    bad("mode 0 0 1 0", "unknown");
    bad("wave 0 0 nan 0", "decimal");
    bad("wave 2.1 0 0 1", "integer");
    bad("wave 0 0 1", "missing");
    bad("wave 1 1 0 1 x", "unexpected");
    bad("wave 0 0 1 1\nwave 0 0 1 1", "duplicate wave");
    bad("wave 9 1 1 1", "unresolved");
    bad("gauge Q -1 0 1 1 1", "beyond");
    bad("gauge X 1 1 0 1 1", "criteria");
    bad("read Q 1 1 1", "unknown gauge");
    bad("read Q 11 1 1", "stamp");
    bad("drop Q 1 0", "stamp");
    bad("window A 1 4", "together");
    bad("gauge ? 1 1 1 1 1", "identifier");
    std::istringstream clean(header + "# calm\n");
    auto reference = Trial(parse(clean)).run();
    require(reference.verdict == "REFERENCE", "no devices");
    near(reference.worstDrift, 0);
}

void recovery() {
    auto plan = load("buoys");
    plan.windows[0].last = 201;
    rejects<std::invalid_argument>([&]{ Trial test(plan); }, "overlapping");
    plan.windows[0].last = 200;
    plan.readings.push_back({"Pier",200,3,0.5});
    rejects<std::invalid_argument>([&]{ Trial(plan).run(); }, "conflicting");
    plan.readings.pop_back();
    plan.time.dt = 0.2;
    rejects<std::invalid_argument>([&]{ Trial(plan).run(); }, "unstable");
    plan.time.dt = 0.005;
    plan.time.tolerance = 1e-14;
    rejects<std::runtime_error>([&]{ Trial(plan).run(); }, "balance drift");
    plan.time.tolerance = 1e-6;
    Trial ready(plan);
    auto first = ready.run();
    auto repeat = ready.run();
    require(first.verdict == "QUALIFIED", "recovered");
    near(first.windows[0].gross, repeat.windows[0].gross, 0);
    plan.stations.clear();
    plan.readings.clear();
    auto dry = Trial(plan).run();
    require(dry.verdict == "SIMULATION", "unwitnessed");
    near(dry.windows[0].qualified, 0);
}

void partialCredit() {
    auto plan = load("buoys");
    plan.machines[0].stroke = 0.002;
    auto result = Trial(plan).run();
    require(result.verdict == "DERATE", "one converter fails");
    require(result.windows[0].accepted == 2, "early both credited");
    require(result.windows[1].accepted == 1, "late single credit");
    require(result.windows[1].unsafe == 1, "stroke count");
    near(result.windows[1].qualified, result.deliveries[3].energy);
    require(result.windows[1].gross > result.windows[1].qualified, "keep excluded work");
    plan.readings.push_back({"Pier",100,2,0.6});
    auto invalid = Trial(plan).run();
    require(invalid.verdict == "REMEASURE", "station overrides stroke");
    near(invalid.windows[1].gross, result.windows[1].gross);
    near(invalid.windows[1].qualified, 0);
    require(invalid.windows[1].unsafe == 1, "do not erase trip");
    plan.readings.push_back({"Pier",100,3,0.17});
    auto restored = Trial(plan).run();
    near(restored.windows[1].qualified, result.windows[1].qualified);
}

void gaps() {
    auto plan = load("buoys");
    plan.windows = {{"first",50,100},{"second",300,400}};
    auto cut = Trial(plan).run();
    require(cut.windows.size() == 2, "disjoint windows");
    double late = cut.trace.back().energy.delivered - cut.trace[3].energy.delivered;
    near(cut.windows[1].gross, late);
    require(cut.windows[0].gross < cut.trace[1].energy.delivered, "exclude warmup");
    auto entire = Trial(load("buoys")).run();
    near(entire.trace.back().energy.delivered, cut.trace.back().energy.delivered);
    near(entire.transfers[0].received, cut.transfers[0].received);
    near(entire.transfers[1].returned, cut.transfers[1].returned);
}

void budgets() {
    auto plan = load("corner");
    plan.time.steps = 200000;
    rejects<std::invalid_argument>([&]{ plan.validate(); }, "work budget");
    plan.time.steps = 500;
    plan.pool.nx = 0;
    rejects<std::invalid_argument>([&]{ plan.validate(); }, "subdivisions");
    plan.pool.nx = 128;
    plan.stations[0].name = plan.windows[0].name;
    rejects<std::invalid_argument>([&]{ plan.validate(); }, "duplicate name");
    plan.stations[0].name = "Face";
    plan.machines[0].drag = -1;
    rejects<std::invalid_argument>([&]{ Trial(plan).run(); }, "mechanics");
    plan.machines[0].drag = 0.2;
    plan.validate();
}

int main() {
    budgets();
    gaps();
    partialCredit();
    corrections();
    coupling();
    cornerTrip();
    frequency();
    inputErrors();
    recovery();
}
