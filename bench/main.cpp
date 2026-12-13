#include "bench/bench.hpp"
#include "bench/reference.hpp"

#include <fstream>
#include <iostream>
#include <stdexcept>

int main(int argc, char** argv) {
    try {
        if (argc == 2 && std::string(argv[1]) == "reference") {
            tank::convergence(std::cout);
            return 0;
        }
        if (argc != 3)
            throw std::invalid_argument("usage: swell reference | {run|trace|memory} SHEET");
        std::string action = argv[1];
        if (action != "run" && action != "trace" && action != "memory")
            throw std::invalid_argument("unknown action " + action);
        std::ifstream file(argv[2]);
        if (!file)
            throw std::invalid_argument("cannot open sheet");
        auto sheet = tank::parse(file);
        auto report = tank::Trial(sheet).run();
        tank::write(std::cout, sheet, report, action == "trace");
        if (action == "memory") {
            long peak = tank::peakKiB();
            std::cout << "peak_kib=" << peak << '\n';
            if (peak > 65536)
                throw std::runtime_error("64 MiB profile budget exceeded");
        }
        return 0;
    } catch (const std::invalid_argument& e) {
        std::cerr << "input: " << e.what() << '\n';
        return 2;
    } catch (const std::exception& e) {
        std::cerr << "trial: " << e.what() << '\n';
        return 3;
    }
}
