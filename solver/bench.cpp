#include "bench.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <map>
#include <sstream>
#include <stdexcept>
#include <thread>

namespace mix {
namespace {

std::vector<std::string> split(const std::string& line) {
    std::vector<std::string> out;
    std::istringstream in(line);
    std::string v;
    while (std::getline(in, v, ',')) out.push_back(v);
    return out;
}

std::map<std::string, std::size_t> header_index(const std::vector<std::string>& h) {
    std::map<std::string, std::size_t> m;
    for (std::size_t i = 0; i < h.size(); ++i) m[h[i]] = i;
    return m;
}

double number(const std::vector<std::string>& row, const std::map<std::string, std::size_t>& idx,
              const char* key) {
    const auto it = idx.find(key);
    if (it == idx.end()) throw std::invalid_argument(std::string("missing column ") + key);
    std::size_t n = 0;
    const double v = std::stod(row.at(it->second), &n);
    if (n != row.at(it->second).size() || !std::isfinite(v))
        throw std::invalid_argument(std::string("bad number in ") + key);
    return v;
}

std::string label(double d1, double d2) {
    std::ostringstream o;
    o << std::fixed << std::setprecision(3) << d1 << '/' << d2;
    return o.str();
}

std::string verdict_of(bool any_ok, bool all_ok) {
    if (all_ok) return "pass";
    if (any_ok) return "candidate-dependent";
    return "fail";
}

// Aggregates one window's samples into the PlanRun summary.
void summarise_window(const std::vector<WindowSample>& s, double t_lo, double t_hi, double& min_r,
                      double& max_r, double& min_tot, double& end_r, double& end_tot,
                      double& max_comp, double& max_bc, double& max_gap, double& c1_speed,
                      double& c2_speed, double& mix_rate) {
    if (s.empty()) return;
    min_r = 1e9;
    max_r = -1e9;
    min_tot = 1e9;
    max_comp = 0;
    max_bc = 0;
    max_gap = 0;
    double c1s = 0, c2s = 0, w = 0;
    for (const auto& x : s) {
        min_r = std::min(min_r, x.ratio);
        max_r = std::max(max_r, x.ratio);
        min_tot = std::min(min_tot, x.total);
        max_comp = std::max(max_comp, x.compliant);
        max_bc = std::max(max_bc, x.bc);
        max_gap = std::max(max_gap, x.gap);
        c1s += x.c1_speed;
        c2s += x.c2_speed;
        w += 1.0;
    }
    end_r = s.back().ratio;
    end_tot = s.back().total;
    c1_speed = c1s / w;
    c2_speed = c2s / w;
    // Contrast decay rate over the window (positive means mixing).
    if (s.size() >= 2 && s.front().contrast > 1e-30)
        mix_rate = (s.front().contrast - s.back().contrast) / s.front().contrast /
                   std::max(1e-9, (t_hi - t_lo));
    else
        mix_rate = 0;
}

void add_field(Field& a, const Field& b) {
    for (std::size_t q = 0; q < a.size(); ++q) a.data()[q] += b.data()[q];
}

}  // namespace

std::string Observation::describe() const {
    std::ostringstream o;
    o << std::fixed << std::setprecision(4);
    o << (colour == 0 ? "total" : "c1") << " (" << x << ',' << y << ") t=" << t << " = " << value
      << " in [" << lo << ',' << hi << ']' << (saturated() ? " [saturated]" : "");
    return o.str();
}

const Protocol& protocol() {
    static const Protocol p;
    return p;
}

CaseInput parse_case(const std::vector<std::vector<std::string>>& rows, const std::string& name) {
    if (rows.empty()) throw std::invalid_argument("empty scenario table");
    const auto idx = header_index(rows[0]);
    const Protocol& P = protocol();
    CaseInput ci;
    ci.name = name;
    struct FlowRow {
        double t0, t1, level;
    };
    std::vector<FlowRow> flow_rows;

    for (std::size_t r = 1; r < rows.size(); ++r) {
        const auto& row = rows[r];
        if (row.size() != rows[0].size()) throw std::invalid_argument("ragged scenario row");
        if (row[0] != name) continue;
        const std::string kind = row.at(idx.at("kind"));
        const int colour = static_cast<int>(number(row, idx, "color"));
        const double t0 = number(row, idx, "t0");
        const double t1 = number(row, idx, "t1");
        const double x = number(row, idx, "x");
        const double y = number(row, idx, "y");
        const double value = number(row, idx, "value");
        const double lo = number(row, idx, "lo");
        const double hi = number(row, idx, "hi");
        if (!(t1 >= t0)) throw std::invalid_argument("reversed time interval");
        if (!(lo <= hi)) throw std::invalid_argument("empty admitted interval");
        const bool exact = (hi - lo) < 1e-12;
        if (!exact && (value < lo - 1e-12 || value > hi + 1e-12))
            throw std::invalid_argument("nominal value outside admitted interval");

        if (kind == "flow") {
            flow_rows.push_back({t0, t1, value});
        } else if (kind == "feed") {
            if (colour != 1 && colour != 2) throw std::invalid_argument("feed colour");
            ci.feeds.push_back({colour, t0, x, y, value});
        } else if (kind == "extra_feed") {
            if (colour != 2) throw std::invalid_argument("extra feed must be colour 2");
            const FeedEvent e{colour, t0, x, y, value};
            if (t0 < P.bag1_t0 - 1e-12)
                ci.extra_early.push_back(e);
            else if (t0 >= P.bag1_t1 - 1e-12)
                ci.extra_late.push_back(e);
            else
                throw std::invalid_argument(
                    "extra feed falls inside the bag-1 window; neither plan is admissible");
        } else if (kind == "probe") {
            ci.probes.push_back({t0, x, y, colour, value, lo, hi});
        } else if (kind == "repeat") {
            if (colour != 1) throw std::invalid_argument("repeat sample must be colour 1");
            ci.repeat = Observation{t0, x, y, colour, value, lo, hi};
            ci.has_repeat = true;
        } else {
            throw std::invalid_argument("unknown record kind " + kind);
        }
    }
    if (flow_rows.empty()) throw std::invalid_argument("scenario has no flow record");
    if (ci.feeds.empty()) throw std::invalid_argument("scenario has no feed record");
    if (ci.extra_early.size() > 1 || ci.extra_late.size() > 1)
        throw std::invalid_argument("more than one extra feed per plan");

    std::sort(flow_rows.begin(), flow_rows.end(),
              [](const FlowRow& a, const FlowRow& b) { return a.t0 < b.t0; });
    ci.flow.times = {0.0};
    ci.flow.levels = {flow_rows.front().level};
    for (const auto& fr : flow_rows) {
        if (fr.t0 <= 0.0) {
            ci.flow.levels.back() = fr.level;
            continue;
        }
        if (fr.t0 <= ci.flow.times.back() + 1e-12)
            throw std::invalid_argument("overlapping flow segments");
        ci.flow.times.push_back(fr.t0);
        ci.flow.levels.push_back(fr.level);
    }
    ci.flow.shear = true;
    ci.flow.validate();

    // Candidate future sample sites: A is the one the bench actually supplied;
    // B is the protocol alternative that was offered but not measured.
    ci.sites.clear();
    const double repeat_t = ci.has_repeat ? ci.repeat.t : P.repeat_time;
    ci.sites.push_back(CaseInput::Site{"A", P.site_xy[0].first, P.site_xy[0].second, repeat_t, false});
    ci.sites.push_back(CaseInput::Site{"B", P.site_xy[1].first, P.site_xy[1].second, repeat_t, false});
    if (ci.has_repeat) {
        bool matched = false;
        for (auto& s : ci.sites)
            if (std::abs(s.x - ci.repeat.x) < 1e-9 && std::abs(s.y - ci.repeat.y) < 1e-9) {
                s.requested = true;
                matched = true;
            }
        if (!matched) ci.sites.push_back(CaseInput::Site{"supplied", ci.repeat.x, ci.repeat.y, ci.repeat.t, true});
    }
    return ci;
}

std::vector<CaseInput> load_scenarios(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open " + path);
    std::vector<std::vector<std::string>> rows;
    std::string line;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        rows.push_back(split(line));
    }
    if (rows.empty()) throw std::runtime_error("empty scenario file");
    std::vector<std::string> names;
    for (std::size_t r = 1; r < rows.size(); ++r)
        if (std::find(names.begin(), names.end(), rows[r][0]) == names.end())
            names.push_back(rows[r][0]);
    std::vector<CaseInput> out;
    for (const auto& n : names) out.push_back(parse_case(rows, n));
    return out;
}

// ---------- integration ----------

PlanRun run_plan(const CaseInput& ci, const Protocol& p, double d1, double d2,
                 const std::vector<FeedEvent>& extra, const std::string& plan_name) {
    PlanRun r;
    r.d1 = d1;
    r.d2 = d2;
    r.plan = plan_name;

    // Fields 0=colour1, 1=colour2 (base feeds + extra slug share colour-2
    // physics), 2=the extra slug alone (same diffusivity as colour 2).  Tracking
    // the slug separately lets us see how much of it actually reaches bag 2.
    std::vector<double> diffs{d1, d2};
    if (!extra.empty()) diffs.push_back(d2);
    Simulator sim(Grid{p.nx, p.ny}, diffs, ci.flow);

    std::vector<FeedEvent> all = ci.feeds;
    all.insert(all.end(), extra.begin(), extra.end());
    std::sort(all.begin(), all.end(), [](const FeedEvent& a, const FeedEvent& b) { return a.t < b.t; });

    const double dt = p.end_time / p.nsteps;
    Field c1(p.nx, p.ny), c2(p.nx, p.ny);
    Field extra_field(p.nx, p.ny);

    std::size_t next = 0;
    const double probe_t = ci.probes.empty() ? -1.0 : ci.probes.front().t;
    const double probe_x = ci.probes.empty() ? 0.0 : ci.probes.front().x;
    const double probe_y = ci.probes.empty() ? 0.0 : ci.probes.front().y;
    const double repeat_t = ci.has_repeat ? ci.repeat.t : p.repeat_time;

    auto sample_window = [&](const Region& reg, double tn) {
        return region_sample(sim.grid(), c1, c2, reg, tn, p.min_amount, &ci.flow);
    };

    for (int k = 0; k < p.nsteps; ++k) {
        const double t = k * dt;
        while (next < all.size() && all[next].t <= t + 1e-12) {
            const FeedEvent& e = all[next];
            Source s;
            s.field = e.colour == 1 ? 0 : 1;
            s.t0 = e.t;
            s.x = e.x;
            s.y = e.y;
            s.w = p.feed_w;
            s.h = p.feed_h;
            s.value = e.value;
            sim.inject(s);
            if (!extra.empty() && e.t == extra.front().t && e.x == extra.front().x &&
                e.y == extra.front().y) {
                Source es = s;
                es.field = 2;
                sim.inject(es);
            }
            ++next;
        }
        if (std::abs(probe_t - t) <= 0.5 * dt) {
            r.probe_c1 = sample_point(sim.grid(), sim.field(0), probe_x, probe_y);
            r.probe_c2 = sample_point(sim.grid(), sim.field(1), probe_x, probe_y);
            r.probe_pred = ci.probes.empty()
                               ? 0.0
                               : (ci.probes.front().colour == 0 ? r.probe_c1 + r.probe_c2
                                                               : r.probe_c1);
            // Cross-section (exit) mixture at the probe column.
            const int ic = std::min(p.nx - 1, std::max(0, static_cast<int>(probe_x * p.nx)));
            double e1 = 0, e2 = 0;
            for (int j = 0; j < p.ny; ++j) {
                e1 += sim.field(0)(ic, j);
                e2 += sim.field(1)(ic, j);
            }
            r.exit_c1 = e1 / p.ny;
            r.exit_c2 = e2 / p.ny;
            r.exit_ratio = (r.exit_c1 + r.exit_c2) > 0 ? r.exit_c1 / (r.exit_c1 + r.exit_c2) : 0.0;
        }
        if (std::abs(repeat_t - t) <= 0.5 * dt) {
            for (std::size_t s = 0; s < ci.sites.size() && s < 2; ++s)
                r.site_pred[s] = sample_point(sim.grid(), sim.field(0), ci.sites[s].x, ci.sites[s].y);
        }

        sim.step(t, dt);
        const double tn = t + dt;

        c1.fill(0.0);
        add_field(c1, sim.field(0));
        c2.fill(0.0);
        add_field(c2, sim.field(1));

        if (tn >= p.bag1_t0 - 1e-9 && tn <= p.bag1_t1 + 1e-9) {
            const RegionSample q = sample_window(p.bag1, tn);
            if (q.valid) {
                WindowSample w;
                w.t = tn;
                w.ratio = q.ratio;
                w.total = q.mean_total;
                w.compliant = q.compliant_area;
                w.coverage = q.coverage;
                w.bc = q.bc;
                w.gap = q.gap;
                w.c1x = q.c1x; w.c1y = q.c1y; w.c2x = q.c2x; w.c2y = q.c2y;
                w.c1_area = q.c1_area;
                w.c2_area = q.c2_area;
                w.c1_speed = q.c1_speed;
                w.c2_speed = q.c2_speed;
                w.c1_spread = q.c1_spread;
                w.c2_spread = q.c2_spread;
                w.contrast = q.contrast;
                r.bag1.push_back(w);
            }
        }
        if (tn >= p.bag2_t0 - 1e-9 && tn <= p.bag2_t1 + 1e-9) {
            const RegionSample q = sample_window(p.bag2, tn);
            if (q.valid) {
                WindowSample w;
                w.t = tn;
                w.ratio = q.ratio;
                w.total = q.mean_total;
                w.compliant = q.compliant_area;
                w.coverage = q.coverage;
                w.bc = q.bc;
                w.gap = q.gap;
                w.c1x = q.c1x; w.c1y = q.c1y; w.c2x = q.c2x; w.c2y = q.c2y;
                w.c1_area = q.c1_area;
                w.c2_area = q.c2_area;
                w.c1_speed = q.c1_speed;
                w.c2_speed = q.c2_speed;
                w.c1_spread = q.c1_spread;
                w.c2_spread = q.c2_spread;
                w.contrast = q.contrast;
                r.bag2.push_back(w);
            }
        }
    }

    summarise_window(r.bag1, p.bag1_t0, p.bag1_t1, r.bag1_min_ratio, r.bag1_max_ratio,
                     r.bag1_min_total, r.bag1_end_ratio, r.bag1_end_total, r.bag1_max_compliant,
                     r.bag1_max_bc, r.bag1_max_gap, r.bag1_c1_speed, r.bag1_c2_speed,
                     r.bag1_mix_rate);
    summarise_window(r.bag2, p.bag2_t0, p.bag2_t1, r.bag2_min_ratio, r.bag2_max_ratio,
                     r.bag2_min_total, r.bag2_end_ratio, r.bag2_end_total, r.bag2_max_compliant,
                     r.bag2_max_bc, r.bag2_max_gap, r.bag2_c1_speed, r.bag2_c2_speed,
                     r.bag2_mix_rate);
    // Acceptance uses the protocol's ratio definition: c1 over c1+c2 across the
    // participating cells of the region, required to stay in band for the whole
    // window.  The per-cell compliant area is kept as a diagnostic -- it shows
    // how much of the region actually sits at that ratio, and exposes a region
    // whose average passes while its interior is mixed unevenly.
    double b1_min_comp = 1.0, b2_min_comp = 1.0;
    for (const auto& w : r.bag1) b1_min_comp = std::min(b1_min_comp, w.compliant);
    for (const auto& w : r.bag2) b2_min_comp = std::min(b2_min_comp, w.compliant);
    r.bag1_min_compliant = b1_min_comp;
    r.bag2_min_compliant = b2_min_comp;
    r.bag1_ok = !r.bag1.empty() && r.bag1_min_ratio >= p.bag1.ratio_lo - 1e-9 &&
                r.bag1_max_ratio <= p.bag1.ratio_hi + 1e-9 &&
                r.bag1_min_total >= p.bag1_total_floor - 1e-12;
    r.bag2_ok = !r.bag2.empty() && r.bag2_min_ratio >= p.bag2.ratio_lo - 1e-9 &&
                r.bag2_max_ratio <= p.bag2.ratio_hi + 1e-9;
    r.colours_aligned = !r.bag2.empty() && r.bag2_max_bc >= 0.90 && r.bag2_max_gap <= 0.02;

    r.injected1 = sim.injected(0);
    r.injected2 = sim.injected(1);
    r.mass1 = sim.mass(0);
    r.mass2 = sim.mass(1);
    r.mass_rel1 = r.injected1 > 0 ? (r.mass1 - r.injected1) / r.injected1 : 0.0;
    r.mass_rel2 = r.injected2 > 0 ? (r.mass2 - r.injected2) / r.injected2 : 0.0;

    // How much of the extra slug's mass actually sits inside bag 2 at the end.
    r.extra_in_bag2 = 0;
    r.extra_region_ratio = 0;
    if (!extra.empty() && sim.fields() > 2) {
        for (std::size_t q = 0; q < extra_field.size(); ++q) extra_field.data()[q] = sim.field(2).data()[q];
        const double dx = 1.0 / p.nx, dy = 1.0 / p.ny;
        double in = 0;
        for (int j = 0; j < p.ny; ++j) {
            const double yl = j * dy, yr = (j + 1) * dy;
            const double oy = std::max(0.0, std::min(yr, p.bag2.y1) - std::max(yl, p.bag2.y0));
            if (oy <= 0) continue;
            for (int i = 0; i < p.nx; ++i) {
                const double xl = i * dx, xr = (i + 1) * dx;
                double ox = 0.0;
                for (int sh = -1; sh <= 1; ++sh)
                    ox += std::max(0.0, std::min(xr, p.bag2.x1 + sh) - std::max(xl, p.bag2.x0 + sh));
                if (ox > 0) in += extra_field(i, j) * ox * oy;
            }
        }
        r.extra_in_bag2 = in;
        double total = extra_field.sum() * dx * dy;
        r.extra_region_ratio = total > 0 ? in / total : 0.0;
    }
    return r;
}

// ---------- case evaluation ----------

CaseReport evaluate(const CaseInput& ci) {
    const Protocol& P = protocol();
    CaseReport rep;
    rep.name = ci.name;

    struct PlanDef {
        std::string name;
        std::vector<FeedEvent> extra;
    };
    std::vector<PlanDef> plans;
    plans.push_back({"baseline", {}});
    if (!ci.extra_early.empty()) plans.push_back({"early", ci.extra_early});
    if (!ci.extra_late.empty()) plans.push_back({"late", ci.extra_late});

    struct Work {
        const PlanDef* plan;
        std::array<double, 2> d;
    };
    std::vector<Work> work;
    for (const auto& pd : plans)
        for (const auto& dd : P.diffusivities) work.push_back({&pd, dd});
    rep.runs.resize(work.size());
    int nthreads = 2;
    if (const char* env = std::getenv("BENCH_THREADS")) nthreads = std::atoi(env);
    nthreads = std::max(1, std::min<int>(nthreads, static_cast<int>(work.size())));
    std::atomic<std::size_t> cursor{0};
    auto worker = [&]() {
        for (;;) {
            const std::size_t k = cursor.fetch_add(1);
            if (k >= work.size()) return;
            rep.runs[k] = run_plan(ci, P, work[k].d[0], work[k].d[1], work[k].plan->extra,
                                   work[k].plan->name);
        }
    };
    if (nthreads == 1) {
        worker();
    } else {
        std::vector<std::thread> pool;
        for (int t = 0; t < nthreads; ++t) pool.emplace_back(worker);
        for (auto& th : pool) th.join();
    }

    // Candidate labels and observation compatibility (baseline plan only: the
    // probe is measured at t=0.4, before any extra feed decision takes effect
    // in the reading, so all plans give the same probe prediction).
    const std::size_t ncand = P.diffusivities.size();
    rep.candidates.clear();
    for (const auto& dd : P.diffusivities) rep.candidates.push_back(label(dd[0], dd[1]));
    rep.admitted_probe.assign(ncand, false);
    rep.admitted_repeat.assign(ncand, false);
    rep.probe_text = ci.probes.empty() ? "(none)" : ci.probes.front().describe();
    rep.repeat_text = ci.has_repeat ? ci.repeat.describe() : "(no extra sample)";
    rep.has_repeat = ci.has_repeat;

    // Which runs are the baseline ones (no extra feed) per candidate.
    std::vector<const PlanRun*> baseline(ncand, nullptr);
    for (std::size_t k = 0; k < rep.runs.size(); ++k)
        for (std::size_t c = 0; c < ncand; ++c)
            if (rep.runs[k].plan == "baseline" &&
                std::abs(rep.runs[k].d1 - P.diffusivities[c][0]) < 1e-12) {
                baseline[c] = &rep.runs[k];
            }

    // The extra sample is reported by colour, not total, so a saturated total
    // probe tells us nothing extra.  Score each candidate on the baseline run
    // (the probe is taken before any extra feed decision could reach it).
    for (std::size_t c = 0; c < ncand; ++c) {
        if (!baseline[c]) continue;
        const bool probe_ok =
            ci.probes.empty() || ci.probes.front().admits(baseline[c]->probe_pred);
        bool repeat_ok = true;
        if (ci.has_repeat) {
            // The supplied repeat station is the one the bench actually used.
            int site = 0;
            for (std::size_t s = 0; s < ci.sites.size() && s < 2; ++s)
                if (ci.sites[s].requested) site = static_cast<int>(s);
            repeat_ok = ci.repeat.admits(baseline[c]->site_pred[site]);
        }
        rep.admitted_probe[c] = probe_ok;
        rep.admitted_repeat[c] = probe_ok && repeat_ok;
        // Candidate compatibility is a property of the diffusivities and the
        // fixed observations, so every plan's run with the same pair inherits it.
        for (auto& r : rep.runs)
            if (std::abs(r.d1 - P.diffusivities[c][0]) < 1e-12 &&
                std::abs(r.d2 - P.diffusivities[c][1]) < 1e-12) {
                r.probe_ok = probe_ok;
                r.repeat_ok = repeat_ok;
            }
    }
    for (std::size_t c = 0; c < ncand; ++c)
        if (rep.admitted_repeat[c]) rep.retained_labels.push_back(rep.candidates[c]);

    // Site comparison: which offered site best separates the candidates, and
    // is its predicted value inside the valid band for the retained set?
    const bool repeat_known = ci.has_repeat;
    for (std::size_t s = 0; s < ci.sites.size() && s < 2; ++s) {
        CaseReport::SiteEval ev;
        ev.label = ci.sites[s].label;
        ev.x = ci.sites[s].x;
        ev.y = ci.sites[s].y;
        ev.t = ci.sites[s].t;
        ev.requested = ci.sites[s].requested;
        double lo = 1e9, hi = -1e9, sum = 0;
        int n = 0, in_band = 0;
        double band_lo = 1e9, band_hi = -1e9;
        for (std::size_t c = 0; c < ncand; ++c) {
            if (!baseline[c]) continue;
            const double v = baseline[c]->site_pred[s];
            lo = std::min(lo, v);
            hi = std::max(hi, v);
            sum += v;
            ++n;
            // With no repeat yet, the protocol's displayed band is the one
            // implied by a saturated-or-not colour-1 reading.  Use [0.01,0.12]
            // from the boundary file when present, else open.
            const double blo = repeat_known ? ci.repeat.lo : 0.01;
            const double bhi = repeat_known ? ci.repeat.hi : 0.12;
            if (v >= blo - 1e-12 && v <= bhi + 1e-12) {
                ++in_band;
                band_lo = std::min(band_lo, v);
                band_hi = std::max(band_hi, v);
            }
        }
        ev.mean = n ? sum / n : 0;
        ev.spread = n ? (hi - lo) : 0;
        ev.usable_spread = (in_band >= 2) ? (band_hi - band_lo) : 0;
        ev.in_band = in_band;
        // A site can only disambiguate if, within the calibration band, the
        // predicted colour-1 readings still differ between candidates.  The
        // signal ratio is that usable spread against the band's own width; a
        // value near zero means any reading there is consistent with every
        // candidate, so the sample cannot narrow the reachable set.
        const double band_width = repeat_known ? std::max(1e-9, ci.repeat.hi - ci.repeat.lo)
                                               : 0.11;
        ev.signal_ratio = ev.usable_spread / band_width;
        // How many candidates remain if this site's exact reading were added:
        // simulate a reading at the mean and keep those within a quarter of the
        // usable spread (a conservative resolution).
        const double tol = std::max(0.25 * ev.usable_spread, 1e-12);
        int remain = 0;
        for (std::size_t c = 0; c < ncand; ++c)
            if (baseline[c] && std::abs(baseline[c]->site_pred[s] - ev.mean) <= tol) ++remain;
        ev.reduced_candidates = remain;
        ev.why = ev.signal_ratio > 0.05 && ev.in_band >= 2
                     ? "reading varies across candidates inside the band; a sample here narrows the set"
                     : "reading is nearly the same for every candidate inside the band";
        if (ev.in_band == 0) ev.why += "; predicted reading lies outside the valid band";
        rep.sites.push_back(ev);
    }
    rep.recommended_site = 0;
    for (std::size_t s = 1; s < rep.sites.size(); ++s) {
        // Prefer the site whose in-band reading separates candidates most, then
        // the one that survives in the calibration band for more candidates.
        const auto& a = rep.sites[s];
        const auto& b = rep.sites[rep.recommended_site];
        if (a.signal_ratio > b.signal_ratio + 1e-12 ||
            (std::abs(a.signal_ratio - b.signal_ratio) <= 1e-12 && a.in_band > b.in_band))
            rep.recommended_site = static_cast<int>(s);
    }

    // Plan verdicts using retained candidates.
    for (const auto& pd : plans) {
        CaseReport::PlanVerdict pv;
        pv.plan = pd.name;
        bool any1 = false, all1 = true, any2 = false, all2 = true;
        bool disturbs = false, helps = false, reaches = false;
        double frac = 0;
        bool any_candidate_in_run = false;
        for (std::size_t k = 0; k < rep.runs.size(); ++k) {
            const PlanRun& r = rep.runs[k];
            if (r.plan != pd.name) continue;
            // Retained-candidate filter: the plan's own probe prediction must
            // still agree with the observations.
            const bool cand_ok = r.probe_ok && r.repeat_ok;
            if (!cand_ok) continue;
            any_candidate_in_run = true;
            any1 = any1 || r.bag1_ok;
            all1 = all1 && r.bag1_ok;
            any2 = any2 || r.bag2_ok;
            all2 = all2 && r.bag2_ok;
            if (r.plan == "early") {
                for (const auto& base : rep.runs)
                    if (base.plan == "baseline" && std::abs(base.d1 - r.d1) < 1e-12) {
                        if (std::abs(r.bag1_min_ratio - base.bag1_min_ratio) > 0.02 ||
                            std::abs(r.bag1_max_ratio - base.bag1_max_ratio) > 0.02)
                            disturbs = true;
                    }
            }
            if (r.plan != "baseline") {
                for (const auto& base : rep.runs)
                    if (base.plan == "baseline" && std::abs(base.d1 - r.d1) < 1e-12)
                        if (r.bag2_max_ratio < base.bag2_max_ratio - 0.005) helps = true;
                reaches = r.extra_region_ratio > 1e-2;
                frac = r.extra_region_ratio;
            }
        }
        if (!any_candidate_in_run) {
            pv.bag1 = "no admissible candidate";
            pv.bag2 = "no admissible candidate";
        } else {
            pv.bag1 = verdict_of(any1, all1);
            pv.bag2 = verdict_of(any2, all2);
        }
        pv.disturbs_bag1 = disturbs;
        pv.helps_bag2 = helps;
        pv.extra_reaches_bag2 = reaches;
        pv.extra_fraction_bag2 = frac;
        rep.plans.push_back(pv);
    }

    const auto& base = rep.plans.front();
    rep.bag1_verdict = base.bag1;
    rep.bag2_verdict = base.bag2;
    for (const auto& pv : rep.plans)
        if (pv.plan != "baseline" && pv.bag2 == "pass") rep.plan_verdict = "reachable";
    if (rep.plan_verdict.empty()) rep.plan_verdict = base.bag2;

    // ----- findings -----
    const PlanRun* b0 = nullptr;
    for (const auto& r : rep.runs)
        if (r.plan == "baseline" && std::abs(r.d1 - P.diffusivities[0][0]) < 1e-12) b0 = &r;

    // 1. The exit average can look acceptable while the local regions do not.
    if (b0) {
        const double exit_ratio = (b0->exit_c1 + b0->exit_c2) > 0
                                      ? b0->exit_c1 / (b0->exit_c1 + b0->exit_c2)
                                      : 0.0;
        std::ostringstream f;
        f << std::fixed << std::setprecision(3);
        f << "exit-average colour-1 fraction at x=0.5 is " << exit_ratio
          << " (bag-1 band " << P.bag1.ratio_lo << "-" << P.bag1.ratio_hi << "), yet the bag-1 "
          << "region reads " << b0->bag1_min_ratio << ".." << b0->bag1_max_ratio
          << " and bag 2 reads " << b0->bag2_min_ratio << ".." << b0->bag2_max_ratio
          << "; the average cannot certify either region";
        rep.findings.push_back(f.str());
    }

    // 1b. Per-colour transport speeds and the mixing rate the model predicts.
    if (b0) {
        std::ostringstream f;
        f << std::fixed << std::setprecision(3);
        f << "mass-weighted mixing speed in bag 1: colour 1 " << b0->bag1_c1_speed
          << ", colour 2 " << b0->bag1_c2_speed << " (contrast rate " << b0->bag1_mix_rate
          << ", >0 homogenising, <0 still separating); bag 2: colour 1 " << b0->bag2_c1_speed
          << ", colour 2 " << b0->bag2_c2_speed << " (contrast rate " << b0->bag2_mix_rate << ")";
        rep.findings.push_back(f.str());
    }

    // 2. Saturation degeneracy: if a total reading sits at the display ceiling,
    //    two different (c1,c2) splits give the same displayed colour, so the
    //    probe cannot separate the candidates.
    if (!ci.probes.empty() && ci.probes.front().saturated()) {
        rep.findings.push_back(
            "the total probe reading is saturated at its display ceiling: several (c1,c2) splits "
            "produce the same colour, so neither the probe nor an exit average can separate the "
            "candidate diffusivities");
    }

    // 3. Retained candidate set.
    {
        std::ostringstream f;
        f << std::fixed << std::setprecision(3);
        f << "retained diffusivity candidates after the probe"
          << (ci.has_repeat ? " and repeat sample" : "") << ": " << rep.retained_labels.size()
          << " of " << rep.candidates.size();
        if (!rep.retained_labels.empty()) {
            f << " (";
            for (std::size_t k = 0; k < rep.retained_labels.size(); ++k)
                f << (k ? ", " : "") << rep.retained_labels[k];
            f << ')';
        }
        rep.findings.push_back(f.str());
    }

    // 4. Extra-feed plan review.
    for (const auto& pv : rep.plans) {
        if (pv.plan == "baseline") continue;
        std::ostringstream f;
        f << std::fixed << std::setprecision(4);
        f << "extra feed (" << pv.plan << "): bag-1 "
          << (pv.disturbs_bag1 ? "is disturbed (ratio shifts by >0.02)" : "keeps its ratio")
          << "; bag 2 " << (pv.helps_bag2 ? "ratio shifts down" : "ratio barely changes")
          << "; " << std::setprecision(2) << 100 * pv.extra_fraction_bag2
          << "% of the extra slug's mass ends up in bag 2";
        rep.findings.push_back(f.str());
    }

    // 5. Site recommendation and why.
    {
        const auto& s = rep.sites[rep.recommended_site];
        std::ostringstream f;
        f << std::fixed << std::setprecision(4);
        f << "recommended extra-sample site " << s.label << " (" << s.x << ',' << s.y
          << "): colour-1 prediction spans " << s.spread << " across candidates, "
          << s.usable_spread << " of it inside the calibrated band (signal ratio "
          << std::setprecision(2) << s.signal_ratio << "); a sample here would leave about "
          << s.reduced_candidates << " of " << rep.candidates.size() << " candidates";
        if (s.in_band < static_cast<int>(rep.candidates.size()))
            f << "; " << s.in_band << " candidate readings lie inside the band";
        rep.findings.push_back(f.str());
    }

    // 6. Are the two colour patterns co-located?  If not, an average pass is
    //    meaningless for a local ratio.
    if (b0 && !b0->colours_aligned) {
        std::ostringstream f;
        f << std::fixed << std::setprecision(3);
        f << "bag-2 colour patterns are not co-located (overlap " << b0->bag2_max_bc
          << ", centroid gap " << b0->bag2_max_gap
          << "); the two colours' positions differ, so an average colour cannot stand in for the "
             "local ratio";
        rep.findings.push_back(f.str());
    }

    // 7. Region homogeneity: report the least-covered ratio area in each bag.
    if (b0) {
        std::ostringstream f;
        f << std::fixed << std::setprecision(2);
        f << "fraction of each bag whose local ratio is inside its band: bag-1 "
          << b0->bag1_min_compliant << ", bag-2 " << b0->bag2_min_compliant
          << " (a region can average into band while much of its interior does not)";
        rep.findings.push_back(f.str());
    }

    // ----- decision -----
    // A bag may be released only when every retained candidate passes it, the
    // two colour patterns are co-located, and (for bag 2) a chosen admissible
    // plan reaches the band.  The operator picks one plan, so we look for *any*
    // non-baseline plan that passes bag 2 for every retained candidate, while
    // checking that it does not disturb bag 1's already scheduled window.
    const bool bag1_confirmed = (rep.bag1_verdict == "pass");

    // For each plan decide whether it passes bag 2 for all retained candidates.
    struct CandidatePlan {
        std::string plan;
        bool bag2_all = false;
        bool disturbs_bag1 = false;
    };
    std::vector<CandidatePlan> plan_ok;
    for (const auto& pv : rep.plans) {
        if (pv.plan == "baseline") continue;
        bool all = true;
        bool any = false;
        for (const auto& r : rep.runs) {
            if (r.plan != pv.plan) continue;
            if (!(r.probe_ok && r.repeat_ok)) continue;
            any = true;
            all = all && r.bag2_ok;
        }
        plan_ok.push_back({pv.plan, any && all, pv.disturbs_bag1});
    }
    // Prefer a plan that brings bag 2 into band without disturbing bag 1; fall
    // back to one that disturbs bag 1 only if it is the sole option.
    std::string chosen_plan;
    for (const auto& cp : plan_ok)
        if (cp.bag2_all && !cp.disturbs_bag1) chosen_plan = cp.plan;
    if (chosen_plan.empty())
        for (const auto& cp : plan_ok)
            if (cp.bag2_all) chosen_plan = cp.plan;

    const bool aligned_all = [&] {
        for (const auto& r : rep.runs)
            if (r.plan == "baseline" && r.probe_ok && r.repeat_ok) return r.colours_aligned;
        return false;
    }();

    if (!bag1_confirmed)
        rep.findings.push_back(
            "bag 1 does not reach its ratio band under every retained candidate; its scheduled "
            "window is not met");
    if (!ci.has_repeat) {
        rep.findings.push_back("no extra sample yet: bag 2 cannot be confirmed");
    } else if (chosen_plan.empty()) {
        rep.findings.push_back(
            "after the re-measurement no admissible extra-feed plan brings bag 2 into band for "
            "every retained candidate");
    } else {
        std::ostringstream f;
        f << "after the re-measurement the '" << chosen_plan
          << "' plan brings bag 2 into band for every retained candidate";
        if (!aligned_all) f << ", but the two colour patterns are not co-located";
        rep.findings.push_back(f.str());
    }

    if (bag1_confirmed && !chosen_plan.empty() && aligned_all && ci.has_repeat)
        rep.recommendation =
            "bag 1 is confirmed and the '" + chosen_plan +
            "' plan passes bag 2 for every retained candidate, so bag 2 may be issued";
    else if (!bag1_confirmed)
        rep.recommendation =
            "bag 1's scheduled window is not met; re-tune before the demo. Do not deliver bag 2 on "
            "an average colour result";
    else if (ci.has_repeat)
        rep.recommendation =
            "bag 2 remains unconfirmed after the re-measurement: no admissible plan brings its "
            "region ratio into band for every retained candidate, so do not deliver it";
    else
        rep.recommendation =
            "take the extra sample at the recommended site first; only then re-issue bag 2, and "
            "only if the retained candidate set and the local ratios both pass";

    // Expose the plan decision on the report.
    rep.recommended_plan = chosen_plan;
    for (auto& pv : rep.plans)
        if (!chosen_plan.empty() && pv.plan == chosen_plan) pv.recommended = true;
    return rep;
}

// ---------- output ----------

void print_text(const std::vector<CaseReport>& reports, std::ostream& os) {
    os << std::fixed;
    for (const auto& rep : reports) {
        os << "case=" << rep.name << "\n";
        os << "  probe: " << rep.probe_text << "\n";
        os << "  repeat: " << rep.repeat_text << "\n";
        os << "  candidates:";
        for (std::size_t c = 0; c < rep.candidates.size(); ++c)
            os << " " << rep.candidates[c] << (rep.admitted_repeat[c] ? "*" : "");
        os << "  (* = retained after probe+repeat)\n";
        os << std::setprecision(3);
        for (const auto& r : rep.runs) {
            os << "  plan=" << r.plan << " D=" << r.d1 << "/" << r.d2
               << " bag1[r=" << r.bag1_min_ratio << ".." << r.bag1_max_ratio
               << " T>=" << r.bag1_min_total << " ok=" << (r.bag1_ok ? 1 : 0) << "]"
               << " bag2[r=" << r.bag2_min_ratio << ".." << r.bag2_max_ratio
               << " bc=" << r.bag2_max_bc << " gap=" << r.bag2_max_gap
               << " ok=" << (r.bag2_ok ? 1 : 0) << "]"
               << " comp1=" << r.bag1_min_compliant << " comp2=" << r.bag2_min_compliant
               << " mixrate=" << r.bag2_mix_rate << " extraFrac=" << r.extra_region_ratio
               << " probe=" << r.probe_pred << " siteA=" << r.site_pred[0]
               << " siteB=" << r.site_pred[1] << "\n";
        }
        os << "  bag1=" << rep.bag1_verdict << " bag2=" << rep.bag2_verdict
           << " plan=" << rep.plan_verdict << "\n";
        for (const auto& pv : rep.plans)
            os << "  plan-review " << pv.plan << ": bag1=" << pv.bag1 << " bag2=" << pv.bag2
               << " disturbs=" << (pv.disturbs_bag1 ? 1 : 0)
               << " slug_frac_bag2=" << pv.extra_fraction_bag2
               << (pv.recommended ? " [recommended]" : "") << "\n";
        for (const auto& s : rep.sites)
            os << "  site=" << s.label << " (" << s.x << "," << s.y << ") spread=" << s.spread
               << " usable=" << s.usable_spread << " mean=" << s.mean
               << (s.requested ? " [supplied]" : "") << "\n";
        for (const auto& f : rep.findings) os << "  note: " << f << "\n";
        os << "  recommendation: " << rep.recommendation << "\n";
    }
}

void print_json(const std::vector<CaseReport>& reports, std::ostream& os) {
    auto esc = [](const std::string& s) {
        std::string o;
        for (char c : s) {
            if (c == '"' || c == '\\') o += '\\';
            o += c;
        }
        return o;
    };
    os << std::fixed << std::setprecision(6);
    os << "{\n  \"cases\": [\n";
    for (std::size_t ci = 0; ci < reports.size(); ++ci) {
        const auto& rep = reports[ci];
        os << "    {\n      \"case\": \"" << esc(rep.name) << "\",\n";
        os << "      \"bag1_verdict\": \"" << rep.bag1_verdict << "\",\n";
        os << "      \"bag2_verdict\": \"" << rep.bag2_verdict << "\",\n";
        os << "      \"plan_verdict\": \"" << rep.plan_verdict << "\",\n";
        os << "      \"recommendation\": \"" << esc(rep.recommendation) << "\",\n";
        os << "      \"recommended_plan\": \"" << esc(rep.recommended_plan) << "\",\n";
        os << "      \"probe\": \"" << esc(rep.probe_text) << "\",\n";
        os << "      \"repeat\": \"" << esc(rep.repeat_text) << "\",\n";
        os << "      \"retained\": [";
        for (std::size_t k = 0; k < rep.retained_labels.size(); ++k)
            os << (k ? ", " : "") << "\"" << rep.retained_labels[k] << "\"";
        os << "],\n      \"runs\": [\n";
        for (std::size_t k = 0; k < rep.runs.size(); ++k) {
            const auto& r = rep.runs[k];
            os << "        {\"plan\": \"" << r.plan << "\", \"d1\": " << r.d1 << ", \"d2\": " << r.d2
               << ", \"bag1_ok\": " << (r.bag1_ok ? "true" : "false")
               << ", \"bag1_ratio\": [" << r.bag1_min_ratio << ", " << r.bag1_max_ratio << "]"
               << ", \"bag1_min_total\": " << r.bag1_min_total
               << ", \"bag2_ok\": " << (r.bag2_ok ? "true" : "false")
               << ", \"bag2_ratio\": [" << r.bag2_min_ratio << ", " << r.bag2_max_ratio << "]"
               << ", \"bag2_bc\": " << r.bag2_max_bc << ", \"bag2_gap\": " << r.bag2_max_gap
               << ", \"bag1_mix_rate\": " << r.bag1_mix_rate
               << ", \"bag2_mix_rate\": " << r.bag2_mix_rate
               << ", \"bag1_speeds\": [" << r.bag1_c1_speed << ", " << r.bag1_c2_speed << "]"
               << ", \"bag2_speeds\": [" << r.bag2_c1_speed << ", " << r.bag2_c2_speed << "]"
               << ", \"probe_pred\": " << r.probe_pred
               << ", \"site_pred\": [" << r.site_pred[0] << ", " << r.site_pred[1] << "]"
               << ", \"probe_ok\": " << (r.probe_ok ? "true" : "false")
               << ", \"repeat_ok\": " << (r.repeat_ok ? "true" : "false")
               << ", \"mass_rel1\": " << r.mass_rel1 << ", \"mass_rel2\": " << r.mass_rel2
               << "}" << (k + 1 < rep.runs.size() ? "," : "") << "\n";
        }
        os << "      ],\n      \"sites\": [\n";
        for (std::size_t k = 0; k < rep.sites.size(); ++k) {
            const auto& s = rep.sites[k];
            os << "        {\"label\": \"" << s.label << "\", \"x\": " << s.x << ", \"y\": " << s.y
               << ", \"spread\": " << s.spread << ", \"usable_spread\": " << s.usable_spread
               << ", \"mean\": " << s.mean << ", \"requested\": " << (s.requested ? "true" : "false")
               << "}" << (k + 1 < rep.sites.size() ? "," : "") << "\n";
        }
        os << "      ],\n      \"findings\": [";
        for (std::size_t k = 0; k < rep.findings.size(); ++k)
            os << (k ? ", " : "") << "\"" << esc(rep.findings[k]) << "\"";
        os << "]\n    }" << (ci + 1 < reports.size() ? "," : "") << "\n";
    }
    os << "  ]\n}\n";
}

void write_csv(const std::vector<CaseReport>& reports, const std::string& prefix) {
    std::ofstream out(prefix + ".csv");
    if (!out) throw std::runtime_error("cannot write csv prefix " + prefix);
    out << "case,plan,d1,d2,bag1_ok,bag1_ratio_min,bag1_ratio_max,bag1_min_total,bag2_ok,"
           "bag2_ratio_min,bag2_ratio_max,bag2_bc,bag2_gap,bag2_mix_rate,probe_pred,siteA,siteB,"
           "probe_ok,repeat_ok,mass_rel1,mass_rel2\n";
    out << std::fixed << std::setprecision(8);
    for (const auto& rep : reports)
        for (const auto& r : rep.runs)
            out << rep.name << ',' << r.plan << ',' << r.d1 << ',' << r.d2 << ','
                << (r.bag1_ok ? 1 : 0) << ',' << r.bag1_min_ratio << ',' << r.bag1_max_ratio << ','
                << r.bag1_min_total << ',' << (r.bag2_ok ? 1 : 0) << ',' << r.bag2_min_ratio << ','
                << r.bag2_max_ratio << ',' << r.bag2_max_bc << ',' << r.bag2_max_gap << ','
                << r.bag2_mix_rate << ',' << r.probe_pred << ',' << r.site_pred[0] << ','
                << r.site_pred[1] << ',' << (r.probe_ok ? 1 : 0) << ',' << (r.repeat_ok ? 1 : 0)
                << ',' << r.mass_rel1 << ',' << r.mass_rel2 << '\n';
}

}  // namespace mix
