// Independent uniform-reference check and convergence study.
//
// Integrates the periodic analytic experiment
//   c = 1 + a cos(2 pi x) cos(pi y),  v = (0.30, 0),  D = d
// on the requested grid and compares the field with samples/reference-*.csv at
// the 17x17 output points.  With --converge it runs three successively refined
// grid/time levels and reports the relative L2 error of each, so the expected
// convergence trend is visible.  Mass drift (relative) is reported at every
// level to check the discrete conservation.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "mix.hpp"

using namespace mix;

namespace {

struct Point {
    double x, y, ref;
};

struct Dataset {
    double a = 0, d = 0, T = 0;
    std::vector<Point> pts;
};

bool load(const char* path, Dataset& ds) {
    std::ifstream in(path);
    std::string line;
    if (!std::getline(in, line) || line != "a,d,t,x,y,reference") return false;
    char* end = nullptr;
    while (std::getline(in, line)) {
        std::vector<double> v;
        std::string tok;
        std::istringstream ss(line);
        while (std::getline(ss, tok, ',')) v.push_back(std::strtod(tok.c_str(), &end));
        if (v.size() != 6) return false;
        ds.a = v[0];
        ds.d = v[1];
        ds.T = v[2];
        ds.pts.push_back({v[3], v[4], v[5]});
    }
    return !ds.pts.empty() && ds.d > 0 && ds.T > 0;
}

struct Error {
    double rel_l2 = 0, max_err = 0, mass_drift = 0, mn = 0, mx = 0;
};

Error run(const Dataset& ds, int nx, int ny, int nsteps) {
    Grid g{nx, ny};
    FlowSchedule flow;
    flow.times = {0.0};
    flow.levels = {0.30};
    flow.shear = false;
    Simulator sim(g, {ds.d}, flow);
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
            sim.field(0)(i, j) = 1.0 + ds.a * std::cos(2 * kPi * g.xc(i)) * std::cos(kPi * g.yc(j));
    const double m0 = sim.mass(0);
    const double dt = ds.T / nsteps;
    for (int s = 0; s < nsteps; ++s) sim.step(s * dt, dt);

    Error e;
    double l2 = 0, ref2 = 0;
    e.mn = 1e300;
    e.mx = -1e300;
    for (const auto& p : ds.pts) {
        const double got = sample_point(g, sim.field(0), p.x, p.y);
        const double d = got - p.ref;
        e.max_err = std::max(e.max_err, std::abs(d));
        l2 += d * d;
        ref2 += p.ref * p.ref;
        e.mn = std::min(e.mn, got);
        e.mx = std::max(e.mx, got);
    }
    e.rel_l2 = std::sqrt(l2 / ref2);
    e.mass_drift = (sim.mass(0) - m0) / m0;
    return e;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::fprintf(stderr, "usage: reference_check reference.csv [nx ny nsteps] [--converge]\n");
        return 2;
    }
    Dataset ds;
    if (!load(argv[1], ds)) {
        std::fprintf(stderr, "failed to read %s\n", argv[1]);
        return 3;
    }
    bool converge = false;
    int nx = 256, ny = 96, nsteps = 300;
    int pos = 0;
    int vals[3];
    for (int i = 2; i < argc; ++i) {
        if (!std::strcmp(argv[i], "--converge")) {
            converge = true;
        } else if (pos < 3) {
            vals[pos++] = std::atoi(argv[i]);
        }
    }
    if (pos >= 1) nx = vals[0];
    if (pos >= 2) ny = vals[1];
    if (pos >= 3) nsteps = vals[2];

    if (!converge) {
        const Error e = run(ds, nx, ny, nsteps);
        std::printf("grid=%dx%d steps=%d min=%.10f max=%.10f max_err=%.3e rel_l2=%.3e\n", nx, ny,
                    nsteps, e.mn, e.mx, e.max_err, e.rel_l2);
        std::printf("mass_rel_drift=%.3e\n", e.mass_drift);
        if (e.rel_l2 > 0.015) {
            std::fprintf(stderr, "relative L2 error %.3e exceeds 0.015\n", e.rel_l2);
            return 5;
        }
        return 0;
    }

    // Three refined levels; each quadruples the cell count and halves the time
    // step, so second order predicts each error to fall by about 4x.
    struct Level {
        int nx, ny, steps;
    };
    const Level levels[3] = {{64, 24, nsteps / 4 > 0 ? nsteps / 4 : 75},
                             {128, 48, nsteps / 2 > 0 ? nsteps / 2 : 150},
                             {256, 96, nsteps}};
    double prev = 0;
    bool ok = true;
    for (int k = 0; k < 3; ++k) {
        const Error e = run(ds, levels[k].nx, levels[k].ny, levels[k].steps);
        std::printf("level=%d grid=%dx%d steps=%d rel_l2=%.6e max_err=%.6e mass_rel=%.3e", k,
                    levels[k].nx, levels[k].ny, levels[k].steps, e.rel_l2, e.max_err,
                    e.mass_drift);
        if (k > 0 && prev > 0) {
            const double ratio = prev / e.rel_l2;
            std::printf(" reduction=%.2fx", ratio);
            if (!(ratio > 1.5)) ok = false;
        }
        std::printf("\n");
        prev = e.rel_l2;
        if (e.rel_l2 > 0.015) ok = false;
    }
    std::printf("%s\n", ok ? "convergence=ok" : "convergence=FAILED");
    return ok ? 0 : 6;
}
