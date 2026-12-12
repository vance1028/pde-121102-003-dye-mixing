// Bench driver.  Reads the synthetic trough scenario, integrates the two-tracer
// field for every admissible diffusivity candidate and every admissible
// extra-feed plan, and reports ownership, concentration ratios, plan review and
// probe placement.  Nothing here measures a real facility.
//
//   bench samples/scenarios.csv [normal|boundary]
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <sys/resource.h>
#include <vector>

#include "bench.hpp"

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "usage: bench scenarios.csv [normal|boundary]\n";
        return 2;
    }
    const std::string path = argv[1];
    std::string only, csv_prefix;
    bool json = false;
    for (int i = 2; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--json") { json = true; continue; }
        if (a == "--csv-prefix" && i + 1 < argc) { csv_prefix = argv[++i]; continue; }
        only = a;
    }
    try {
        const auto cases = mix::load_scenarios(path);
        std::vector<mix::CaseReport> reports;
        for (const auto& c : cases) {
            if (!only.empty() && c.name != only) continue;
            reports.push_back(mix::evaluate(c));
        }
        if (reports.empty()) {
            std::cerr << "no matching scenario\n";
            return 3;
        }
        if (!csv_prefix.empty()) mix::write_csv(reports, csv_prefix);
        if (json) mix::print_json(reports, std::cout);
        else mix::print_text(reports, std::cout);
        struct rusage ru{};
        getrusage(RUSAGE_SELF, &ru);
        std::cerr << "peak_rss_kib=" << ru.ru_maxrss << "\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 4;
    }
}
