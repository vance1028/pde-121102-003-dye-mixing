// Transient two-dimensional transport of synthetic tracer fields in a
// transparent circulation trough.
//
// Domain: x periodic on [0,1]; y in [0,1] with zero-flux walls.  Uniform
// nx x ny cell-centred grid.  Velocity v = (vx(y,t), 0):
//   shear profile     : vx = level*(0.8 + 0.4 y)   (bench circulation pump)
//   uniform reference : vx = level                 (analytic reference test)
//
// Advection: conservative flux-form MUSCL reconstruction (Koren limiter) with
// the face velocity evaluated from the analytic profile.  A face flux is shared
// by its two neighbouring cells and vx does not depend on x, so the discrete
// divergence is exactly zero (including on the periodic seam) and every
// transport sub-step conserves total mass to round-off.  SSP-RK2, sub-cycled to
// CFL <= 0.5.
//
// Diffusion: locally one-dimensional implicit Backward Euler with a symmetric
// x(h/2)-y(h)-x(h/2) sweep, each direction solved by a periodic cyclic-
// tridiagonal (x) or Neumann tridiagonal (y) solver.  Unconditionally stable,
// conservative and positivity preserving.  Each scalar field carries its own
// diffusivity; fields are independent (no chemical reaction), so any colour's
// concentration is the sum of its source fields.
//
// Advection and diffusion are combined with Strang splitting A/2 D A/2.
// All work buffers are allocated once in the constructor.
#pragma once

#include <cstddef>
#include <vector>

namespace mix {

inline constexpr double kPi = 3.14159265358979323846264338327950288;

struct Grid {
    int nx = 256;
    int ny = 96;
    double dx() const { return 1.0 / nx; }
    double dy() const { return 1.0 / ny; }
    double xc(int i) const { return (i + 0.5) / nx; }
    double yc(int j) const { return (j + 0.5) / ny; }
};

class Field {
public:
    Field() = default;
    Field(int nx, int ny) : nx_(nx), ny_(ny), a_(static_cast<std::size_t>(nx) * ny, 0.0) {}
    int nx() const { return nx_; }
    int ny() const { return ny_; }
    std::size_t size() const { return a_.size(); }
    double& operator()(int i, int j) { return a_[static_cast<std::size_t>(j) * nx_ + i]; }
    double operator()(int i, int j) const { return a_[static_cast<std::size_t>(j) * nx_ + i]; }
    std::vector<double>& data() { return a_; }
    const std::vector<double>& data() const { return a_; }
    void fill(double v);
    double sum() const;
    double minimum() const;
    double maximum() const;

private:
    int nx_ = 0, ny_ = 0;
    std::vector<double> a_;
};

// Piecewise-constant circulation level.  Segment k applies on
// [times[k], times[k+1]); the vectors are non-empty and strictly increasing and
// times[0] == 0.
struct FlowSchedule {
    std::vector<double> times{0.0, 1.0};
    std::vector<double> levels{0.3, 0.3};
    bool shear = true;
    void validate() const;
    std::size_t segment(double t) const;
    double level_at(double t) const;
    double vx(double y, double t) const;
    double vmax(double t) const;  // max |vx| over y
};

// One instantaneous pigment injection into field `field`.  `value` is the
// concentration the source prescribes over the w x h rectangle centred at
// (x,y); the injected mass is therefore value*w*h (independent of the grid).
struct Source {
    int field = 0;
    double t0 = 0.0;
    double x = 0.0, y = 0.0;
    double w = 0.12, h = 0.18;
    double value = 0.0;
};

// Rectangular observation region and its acceptance band.
struct Region {
    double x0 = 0, x1 = 0, y0 = 0, y1 = 0;
    double ratio_lo = 0, ratio_hi = 1;
};

// Area statistics of two colour fields over a region at one time.
struct RegionSample {
    double t = 0;
    double mean_total = 0;      // area mean of c1+c2 over the whole region
    double ratio = 0;           // c1/(c1+c2) over participating cells
    double coverage = 0;        // participating area / region area
    double compliant_area = 0;  // fraction of region with total>=floor and ratio in band
    double bc = 0;              // Bhattacharyya overlap of the two colour patterns
    double gap = 0;             // distance between colour centroids
    double c1x = 0, c1y = 0, c2x = 0, c2y = 0;
    double c1_area = 0, c2_area = 0;  // region integrals of each colour
    double c1_speed = 0, c2_speed = 0;    // mass-weighted mean vx per colour
    double c1_spread = 0, c2_spread = 0;  // mass-weighted rms vx per colour
    double contrast = 0;                  // L2 norm of (c1-c2) over the region
    double max_total = 0;
    bool valid = false;
};

// Precomputed cyclic-tridiagonal factorisation for the periodic x-diffusion.
struct PeriodicFactor {
    int n = 0;
    double a = -1.0;
    double off = 0.0;
    std::vector<double> mfac, cp, y0, y1;  // factorisation + T^{-1}e0, T^{-1}e_{n-1}
    double m00 = 1.0, m01 = 0.0, m10 = 0.0, m11 = 1.0;
};


// Per-step diagnostics for one scalar field.
struct FieldDiag {
    double mass = 0;        // integral of the field
    double cx = 0, cy = 0;  // centroid (mass weighted)
    double variance = 0;    // mass-weighted variance about the centroid
    double ux = 0;          // mass-weighted x advection speed
    double uspread = 0;     // mass-weighted rms spread of vx (shear dispersion speed)
    double min = 0, max = 0;
};

class Simulator {
public:
    // One diffusivity per field; all fields share the velocity field.
    Simulator(const Grid& g, std::vector<double> diffusivities, FlowSchedule flow);

    // Instantaneous injection at the current state.  Returns the mass added.
    double inject(const Source& s);

    // Advance from t to t+dt.  Internal sub-steps respect flow switches.
    void step(double t, double dt);

    std::size_t fields() const { return c_.size(); }
    const Grid& grid() const { return g_; }
    const FlowSchedule& flow() const { return flow_; }
    Field& field(std::size_t k) { return c_[k]; }
    const Field& field(std::size_t k) const { return c_[k]; }
    double diffusivity(std::size_t k) const { return d_[k]; }

    double mass(std::size_t k) const;
    double injected(std::size_t k) const { return injected_[k]; }
    FieldDiag diagnose(std::size_t k, double level) const;

    // out = sum of listed fields (out must already be sized).
    static void combine(const std::vector<const Field*>& parts, Field& out);

private:
    void advect(Field& c, double level, double h);
    void build_flux(const Field& c, double level);
    void diffuse_x(Field& c, double d, double h);
    void diffuse_y(Field& c, double d, double h);
    void diffuse(Field& c, double d, double h);

    Grid g_;
    std::vector<double> d_;
    FlowSchedule flow_;
    std::vector<Field> c_;
    std::vector<double> injected_;
    Field stage_;
    std::vector<double> flux_, residue_;
    std::vector<double> rhs_x_, sol_x_, work_x_;
    std::vector<double> rhs_y_, sol_y_, cp_y_, dp_y_;
    std::vector<double> dp_per_;
    PeriodicFactor pfac_;
    double pfac_a_ = -1.0;
    int pfac_n_ = 0;
};

// Bilinear cell-centre sample: periodic in x, zero-flux mirror at y walls.
double sample_point(const Grid& g, const Field& c, double x, double y);
double sample_point(const Grid& g, const std::vector<const Field*>& parts, double x, double y);

// Region statistics for c1 and c2 at time t.  `floor` is the participation
// threshold; region ratio/compliance use it.
RegionSample region_sample(const Grid& g, const Field& c1, const Field& c2, const Region& r,
                           double t, double floor, const FlowSchedule* flow = nullptr);

}  // namespace mix
