#pragma once
#include "bench/bench.hpp"
#include <cmath>
#include <iostream>
#include <sstream>
#include <stdexcept>

using namespace tank;

inline void require(bool condition, const std::string& reason) {
    if (!condition)
        throw std::runtime_error(reason);
}

inline void near(double actual, double expected, double epsilon = 1e-11) {
    if (!(std::abs(actual - expected) <= epsilon)) {
        std::ostringstream out;
        out.precision(17);
        out << "got " << actual << " expected " << expected << " within " << epsilon;
        throw std::runtime_error(out.str());
    }
}

template<class Exception, class F>
void rejects(F work, const std::string& fragment) {
    try {
        work();
    } catch (const Exception& e) {
        require(std::string(e.what()).find(fragment) != std::string::npos, e.what());
        return;
    }
    throw std::runtime_error("expected rejection: " + fragment);
}

inline Float device() {
    return {"Test", {1.25,1.5}, 2, 1, 0.5, 0.25, 1, 0.5, 1, 0, 0};
}
