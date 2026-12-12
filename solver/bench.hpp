// Bench evaluation: scenario parsing, two-plan transient integration,
// ownership / concentration-ratio / plan review, probe placement and the
// post-repeat recheck.
//
// All numbers are model outputs of the synthetic bench; none of it is a
// measurement of a real facility.  The file supplies feed/probe rows with
// admitted intervals lo/hi; the protocol (protocol.md) fixes geometry, the
// diffusivity candidates and the acceptance bands.
//
// Observation semantics (important):
//   lo..hi is the reading's admitted interval -- the calibrated band in which
//   the instrument's value is trustworthy.  A reading pinned at hi is
//   "saturated": the display clips there, so any larger true value looks the
//   same and the reading only bounds the value from below.  Two different
//   concentration pairs that both sum to a saturated value are therefore
//   indistinguishable to a total probe.  A candidate diffusivity survives an
//   observation iff its predicted reading lies inside the admitted interval (or
//   at/above hi when saturated).
#pragma once

#include <array>
#include <iosfwd>
#include <string>
#include <vector>

#include "mix.hpp"

namespace mix {

struct FeedEvent {
    int colour = 0;  // 1 or 2
    double t = 0;
    double x = 0, y = 0;
    double value = 0;
};

struct Observation {
    double t = 0, x = 0, y = 0;
    int colour = 0;  // 0 = c1+c2, 1 = c1
    double value = 0, lo = 0, hi = 1;
    bool has_interval() const { return (hi - lo) > 1e-12; }
    // Saturation means an interval-valued reading was pinned at its top, so the
    // true value is only bounded below.  An exact (lo==hi) reading is never
    // saturated: it is known precisely.
    bool saturated() const { return has_interval() && !(value < hi - 1e-12); }
    bool admits(double v) const {
        if (saturated()) return v >= hi - 1e-12;
        return v >= lo - 1e-12 && v <= hi + 1e-12;
    }
    std::string describe() const;
};

struct CaseInput {
    std::string name;
    FlowSchedule flow;
    std::vector<FeedEvent> feeds;
    std::vector<FeedEvent> extra_early;
    std::vector<FeedEvent> extra_late;
    std::vector<Observation> probes;
    Observation repeat;
    bool has_repeat = false;

    struct Site {
        std::string label;
        double x, y, t;
        bool requested;
    };
    std::vector<Site> sites;
};

struct Protocol {
    int nx = 256, ny = 96, nsteps = 300;
    double end_time = 1.0;
    double feed_w = 0.12, feed_h = 0.18;
    double min_amount = 1e-6;
    std::vector<std::array<double, 2>> diffusivities{
        {0.008, 0.012}, {0.012, 0.018}, {0.018, 0.026}};
    Region bag1{0.45, 0.55, 0.45, 0.55, 0.35, 0.65};
    Region bag2{0.70, 0.80, 0.55, 0.65, 0.25, 0.70};
    double bag1_t0 = 0.55, bag1_t1 = 0.70;
    double bag2_t0 = 0.80, bag2_t1 = 1.00;
    double bag1_total_floor = 0.015;
    std::array<std::pair<double, double>, 2> site_xy{{{0.55, 0.65}, {0.72, 0.50}}};
    double repeat_time = 0.5;
};
const Protocol& protocol();

CaseInput parse_case(const std::vector<std::vector<std::string>>& rows, const std::string& name);
std::vector<CaseInput> load_scenarios(const std::string& path);

// One sample inside an observation window.
struct WindowSample {
    double t = 0;
    double ratio = 0;      // c1/(c1+c2) over participating cells
    double total = 0;      // region-mean c1+c2
    double compliant = 0;  // area fraction inside the ratio band
    double coverage = 0;
    double bc = 0;  // Bhattacharyya overlap of the two colour patterns
    double gap = 0; // colour-centroid separation
    double c1x = 0, c1y = 0, c2x = 0, c2y = 0;
    double c1_area = 0, c2_area = 0;  // region integrals of each colour
    double c1_speed = 0, c2_speed = 0;  // mass-weighted mean vx per colour
    double c1_spread = 0, c2_spread = 0;  // mass-weighted rms vx per colour
    double contrast = 0;                  // L2 norm of (c1-c2) over the region
};

// Result of one (diffusivity candidate, plan) integration.
struct PlanRun {
    double d1 = 0, d2 = 0;
    std::string plan;  // "baseline" | "early" | "late"

    std::vector<WindowSample> bag1, bag2;
    double bag1_min_ratio = 1, bag1_max_ratio = 0, bag1_min_total = 1e9;
    double bag1_max_compliant = 0, bag1_min_compliant = 1, bag1_max_bc = 0, bag1_max_gap = 0;
    double bag1_end_ratio = 0, bag1_end_total = 0;
    bool bag1_ok = false;
    double bag2_min_ratio = 1, bag2_max_ratio = 0, bag2_min_total = 1e9, bag2_end_ratio = 0, bag2_end_total = 0;
    double bag2_max_compliant = 0, bag2_min_compliant = 1, bag2_max_bc = 0, bag2_max_gap = 0;
    bool bag2_ok = false;
    bool colours_aligned = false;

    // Mixing: per-colour mean transport speed and the contrast-decay rate over
    // each window (positive = the two colour patterns are homogenising).
    double bag1_c1_speed = 0, bag1_c2_speed = 0, bag1_mix_rate = 0;
    double bag2_c1_speed = 0, bag2_c2_speed = 0, bag2_mix_rate = 0;

    // Model predictions at the probe and the two candidate repeat sites.
    double probe_pred = 0, probe_c1 = 0, probe_c2 = 0;
    double site_pred[2] = {0, 0};

    // Exit (cross-section) mixture at x=0.5: the depth-averaged colour that a
    // bulk probe reports.  This is the quantity that can pass while the
    // region-local ratio fails.
    double exit_c1 = 0, exit_c2 = 0, exit_ratio = 0;
    // For the saturation test: the total at the probe when both colour
    // concentrations are scaled to the top of the display range; the two
    // colours become interchangeable candidates.
    double probe_pair_lo = 0, probe_pair_hi = 0;

    double injected1 = 0, injected2 = 0, mass1 = 0, mass2 = 0;
    double mass_rel1 = 0, mass_rel2 = 0;
    double extra_region_ratio = 0;  // colour-2 mass fraction of the extra slug reaching bag 2
    double extra_in_bag2 = 0;       // colour-2 mass from the extra slug inside bag 2 at end

    bool probe_ok = true, repeat_ok = true;
};

struct CaseReport {
    std::string name;
    std::vector<PlanRun> runs;

    std::string probe_text, repeat_text;
    bool has_repeat = false;
    std::vector<std::string> candidates;         // labels "d1/d2"
    std::vector<bool> admitted_probe;            // per candidate
    std::vector<bool> admitted_repeat;           // per candidate (probe & repeat)
    std::vector<std::string> retained_labels;    // after all observations

    struct SiteEval {
        std::string label;
        double x, y, t;
        bool requested;
        double spread;         // max-min colour-1 prediction over candidates
        double usable_spread;  // spread among in-band predictions
        int in_band;           // candidates whose prediction fits the repeat band
        double mean;           // mean predicted colour-1 reading
        double signal_ratio;   // usable_spread / (noise floor of the band)
        // Does a sample at this site, taken alone, move any candidate out of the
        // set that predicts the same bag-1/bag-2 outcome?  computed from the
        // spread of the retained candidates' bag verdicts.
        int reduced_candidates;  // how many would remain if the sample were added
        std::string why;
    };
    std::vector<SiteEval> sites;
    int recommended_site = 0;

    struct PlanVerdict {
        std::string plan;
        std::string bag1;  // "pass" | "fail" | "candidate-dependent"
        std::string bag2;
        bool disturbs_bag1 = false;
        bool helps_bag2 = false;
        double extra_fraction_bag2 = 0;  // fraction of the extra slug's mass in bag 2
        bool extra_reaches_bag2 = false;
        bool recommended = false;
    };
    std::vector<PlanVerdict> plans;

    std::string bag1_verdict, bag2_verdict, plan_verdict;
    std::string recommended_plan;
    std::string recommendation;
    std::vector<std::string> findings;
};

PlanRun run_plan(const CaseInput& ci, const Protocol& p, double d1, double d2,
                 const std::vector<FeedEvent>& extra, const std::string& plan_name);

CaseReport evaluate(const CaseInput& ci);

void print_text(const std::vector<CaseReport>& reports, std::ostream& os);
void print_json(const std::vector<CaseReport>& reports, std::ostream& os);
void write_csv(const std::vector<CaseReport>& reports, const std::string& prefix);

}  // namespace mix
