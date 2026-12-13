#include "tests/check.hpp"
#include "bench/reference.hpp"
#include <numeric>

void gridWeights() {
    Surface g({12,8,6,2,1});
    near(g.mass(0), 0.03125);
    near(g.mass(g.node(1,1)), 0.125);
    near(g.mass(g.node(1,8)), 0.0625);
    double total = 0;
    for (size_t n = 0; n < g.pool().size(); ++n)
        total += g.mass(n);
    near(total, 12);
    auto corner = g.locate({6,2});
    near(corner.weights[3], 1);
    auto q = g.locate({0.25,0.125});
    Field values(g.pool().size());
    for (int j = 0; j <= 8; ++j)
        for (int i = 0; i <= 12; ++i)
            values[g.node(i,j)] = i + 2*j;
    near(q.read(values), 1.5);
    near(corner.read(values), 28);
    rejects<std::invalid_argument>([&]{ g.locate({6.1,2}); }, "beyond");
    rejects<std::out_of_range>([&]{ g.node(-1,0); }, "node");
}

void symmetry() {
    Surface g({12,8,6,2,1});
    Field a(g.pool().size()), b(a);
    for (size_t n = 0; n < a.size(); ++n) {
        a[n] = std::sin(n);
        b[n] = std::cos(2 * n);
    }
    double left = 0, right = 0, integral = 0;
    for (int j = 0; j <= 8; ++j) {
        for (int i = 0; i <= 12; ++i) {
            size_t n = g.node(i,j);
            left += g.mass(n) * a[n] * g.laplace(b,i,j);
            right += g.mass(n) * b[n] * g.laplace(a,i,j);
            integral += g.mass(n) * g.laplace(a,i,j);
        }
    }
    near(left, right);
    near(integral, 0);
}

void reciprocal() {
    Surface g({8,8,8,8,2});
    Float f = device();
    f.speed = 0.5;
    f.spring = f.pto = 0;
    for (Point at : {Point{0,0}, Point{1.25,1.5}, Point{8,3.5}}) {
        f.site = at;
        Rig r(g,{f});
        State s = Evolution(g,r).start({{0,0,0,2}});
        State d(s);
        g.wave(s,d);
        r.apply(s,d);
        near(d.bodies[0].v, 0.375);
        near(d.bodies[0].heat, 1.125);
        near(d.bodies[0].load, 0.375);
        double momentum = f.mass * d.bodies[0].v;
        double work = d.bodies[0].load;
        for (size_t n = 0; n < s.rate.size(); ++n) {
            momentum += g.mass(n) * d.rate[n];
            work += g.mass(n) * d.rate[n] * s.rate[n];
        }
        near(momentum, 0);
        near(work, -d.bodies[0].heat);
    }
}

void oscillator() {
    Surface g({8,8,8,8,1});
    Float f = device();
    f.mass = 1;
    f.spring = 4;
    f.drag = f.pto = 0;
    f.initial = 0.1;
    Rig r(g, {f});
    Evolution evo(g,r);
    auto state = evo.start({});
    for (int step = 0; step < 100; ++step)
        evo.advance(state, 0.01);
    near(state.bodies[0].z, 0.1 * std::cos(2), 1e-9);
    near(state.bodies[0].v, -0.2 * std::sin(2), 1e-9);
    near(state.rate[0], 0);
    near(state.bodies[0].electric, 0);
    near(state.bodies[0].heat, 0);
}

void decomposition() {
    Surface g({8,12,4,6,1});
    Rig r(g,{});
    std::vector<Mode> modes{{0,0,1,2}, {8,12,0.2,0}, {2,4,0.1,0.3}};
    State s = Evolution(g,r).start(modes);
    Balance book(g,r,s,1e-6);
    Energy e = book.measure(s);
    auto split = Spectrum(g,modes).split(s,e);
    near(split.modes[0].joules, 48);
    near(split.modes[1].height, 0.2);
    near(split.modes[2].rate, 0.3);
    near(split.residual, 0);
    auto missing = Spectrum(g,{modes[0],modes[1]}).split(s,e);
    near(missing.residual, split.modes[2].joules);
}

void guard() {
    Surface g({8,8,8,8,1});
    Float f = device();
    f.site = {0,0};
    f.drag = 10;
    Rig single(g,{f});
    Rig pair(g,{f,f});
    require(pair.stepLimit(g) < single.stepLimit(g), "sum overlapping feedback");
    Evolution evo(g,pair);
    auto s = evo.start({{1,0,1,0}});
    rejects<std::invalid_argument>([&]{ evo.advance(s, single.stepLimit(g)); }, "limit");
    near(s.height.front(), 1);
    Balance audit(g,pair,s,1e-5);
    auto e = audit.measure(s);
    e.lost = 0.1;
    rejects<std::runtime_error>([&]{ audit.check(e); }, "drift");
    e.lost = 0;
    audit.check(e);
    evo.advance(s, evo.maxStep()/10);
    audit.check(audit.measure(s));
    require(audit.deviation() < 1e-7, "after rejection");
}

void analytical() {
    auto a = reference(16);
    auto b = reference(32);
    auto c = reference(64);
    require(a.wall / b.wall > 14, "wall convergence first pair");
    require(b.rms / c.rms > 15, "global convergence");
    require(c.corner < 3e-7, "corner accuracy");
    require(c.velocity < 2e-6, "velocity accuracy");
    require(c.drift < 1e-9, "free field energy");
    rejects<std::invalid_argument>([]{ reference(31); }, "multiple");
}

int main() {
    gridWeights();
    symmetry();
    reciprocal();
    oscillator();
    decomposition();
    guard();
    analytical();
}
