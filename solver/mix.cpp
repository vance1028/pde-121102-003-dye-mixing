#include "mix.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace mix {
namespace {

inline int wrap(int i, int nx) { return (i % nx + nx) % nx; }

// Koren limiter: min(2r, (2+r)/3, 2), zero for r<=0.
inline double koren(double r) {
    if (r <= 0.0) return 0.0;
    return std::min({2.0 * r, (2.0 + r) / 3.0, 2.0});
}

inline double ratio_of(double num, double den) {
    if (std::abs(den) <= 1e-300) return num * den > 0 ? 1e300 : 0.0;
    return num / den;
}

// MUSCL value on the +x face of cell i, upwinded by the face velocity v.
inline double face_x(const Field& c, int i, int j, int nx, double v) {
    const double cm = c(wrap(i - 1, nx), j);
    const double c0 = c(i, j);
    const double cp = c(wrap(i + 1, nx), j);
    if (v >= 0.0) return c0 + 0.5 * koren(ratio_of(cp - c0, c0 - cm)) * (c0 - cm);
    const double c2 = c(wrap(i + 2, nx), j);
    return cp + 0.5 * koren(ratio_of(c0 - cp, cp - c2)) * (cp - c2);
}

// Cyclic-tridiagonal solve (periodic in x): (I - a L) u = rhs.
// A = T + U V^T with T the tridiagonal part (no corner entries),
// U=[e0,e_{n-1}], V=[-a e_{n-1}, -a e0].  Woodbury reduces to Thomas solves
// against T for rhs, e0 and e_{n-1}; `work` must hold 5n doubles.
void periodic_factor(PeriodicFactor& f, int n, double a, std::vector<double>& dp) {
    f.n = n;
    f.a = a;
    f.off = -a;
    const double diag = 1.0 + 2.0 * a;
    f.mfac.assign(static_cast<std::size_t>(n), diag);
    f.cp.assign(static_cast<std::size_t>(n), 0.0);
    f.y0.assign(static_cast<std::size_t>(n), 0.0);
    f.y1.assign(static_cast<std::size_t>(n), 0.0);
    f.cp[0] = (n == 1 ? 0.0 : f.off / diag);
    for (int k = 1; k < n; ++k) {
        f.mfac[static_cast<std::size_t>(k)] = diag - f.off * f.cp[static_cast<std::size_t>(k - 1)];
        f.cp[static_cast<std::size_t>(k)] =
            (k == n - 1 ? 0.0 : f.off / f.mfac[static_cast<std::size_t>(k)]);
    }
    dp.assign(static_cast<std::size_t>(n), 0.0);
    auto solve_t = [&](const double* b, double* out) {
        dp[0] = b[0] / f.mfac[0];
        for (int k = 1; k < n; ++k)
            dp[static_cast<std::size_t>(k)] =
                (b[k] - f.off * dp[static_cast<std::size_t>(k - 1)]) / f.mfac[static_cast<std::size_t>(k)];
        out[n - 1] = dp[static_cast<std::size_t>(n - 1)];
        for (int k = n - 2; k >= 0; --k)
            out[k] = dp[static_cast<std::size_t>(k)] - f.cp[static_cast<std::size_t>(k)] * out[k + 1];
    };
    std::vector<double> e0(static_cast<std::size_t>(n), 0.0), e1(static_cast<std::size_t>(n), 0.0),
        tmp(static_cast<std::size_t>(n), 0.0);
    e0[0] = 1.0;
    e1[n - 1] = 1.0;
    solve_t(e0.data(), f.y0.data());
    solve_t(e1.data(), f.y1.data());
    (void)tmp;
    f.m00 = 1.0 + f.off * f.y0[n - 1];
    f.m01 = f.off * f.y1[n - 1];
    f.m10 = f.off * f.y0[0];
    f.m11 = 1.0 + f.off * f.y1[0];
}

void solve_periodic(const PeriodicFactor& f, const std::vector<double>& rhs, double* u,
                    std::vector<double>& dp, std::vector<double>& xv) {
    const int n = f.n;
    const double off = f.off;
    auto solve_t = [&](const double* b, double* out) {
        dp[0] = b[0] / f.mfac[0];
        for (int k = 1; k < n; ++k)
            dp[static_cast<std::size_t>(k)] =
                (b[k] - off * dp[static_cast<std::size_t>(k - 1)]) / f.mfac[static_cast<std::size_t>(k)];
        out[n - 1] = dp[static_cast<std::size_t>(n - 1)];
        for (int k = n - 2; k >= 0; --k)
            out[k] = dp[static_cast<std::size_t>(k)] - f.cp[static_cast<std::size_t>(k)] * out[k + 1];
    };
    solve_t(rhs.data(), xv.data());
    const double r0 = off * xv[n - 1];
    const double r1 = off * xv[0];
    const double det = f.m00 * f.m11 - f.m01 * f.m10;
    const double z0 = (r0 * f.m11 - f.m01 * r1) / det;
    const double z1 = (f.m00 * r1 - r0 * f.m10) / det;
    for (int k = 0; k < n; ++k) u[k] = xv[k] - f.y0[k] * z0 - f.y1[k] * z1;
}

// Tridiagonal solve with Neumann (zero-coupling) ends: (I - a L) u = rhs.
void solve_neumann(int n, double a, const std::vector<double>& rhs, double* u, double* cp,
                   double* dp) {
    const double off = -a;
    for (int k = 0; k < n; ++k) {
        const double diag = 1.0 + (k == 0 || k == n - 1 ? 1.0 : 2.0) * a;
        if (k == 0) {
            cp[k] = off / diag;
            dp[k] = rhs[0] / diag;
        } else {
            const double m = diag - off * cp[k - 1];
            cp[k] = (k == n - 1 ? 0.0 : off / m);
            dp[k] = (rhs[static_cast<std::size_t>(k)] - off * dp[k - 1]) / m;
        }
    }
    u[n - 1] = dp[n - 1];
    for (int k = n - 2; k >= 0; --k) u[k] = dp[k] - cp[k] * u[k + 1];
}

}  // namespace

void Field::fill(double v) { std::fill(a_.begin(), a_.end(), v); }
double Field::sum() const {
    double s = 0;
    for (double v : a_) s += v;
    return s;
}
double Field::minimum() const { return a_.empty() ? 0 : *std::min_element(a_.begin(), a_.end()); }
double Field::maximum() const { return a_.empty() ? 0 : *std::max_element(a_.begin(), a_.end()); }

void FlowSchedule::validate() const {
    if (times.empty() || times.size() != levels.size())
        throw std::invalid_argument("flow schedule: times/levels mismatch");
    if (times[0] != 0.0) throw std::invalid_argument("flow schedule must start at t=0");
    for (std::size_t k = 1; k < times.size(); ++k)
        if (!(times[k] > times[k - 1])) throw std::invalid_argument("flow switch times");
}
std::size_t FlowSchedule::segment(double t) const {
    std::size_t k = 0;
    while (k + 1 < times.size() && t >= times[k + 1]) ++k;
    return k;
}
double FlowSchedule::level_at(double t) const { return levels[segment(t)]; }
double FlowSchedule::vx(double y, double t) const {
    const double l = level_at(t);
    return shear ? l * (0.8 + 0.4 * y) : l;
}
double FlowSchedule::vmax(double t) const {
    return shear ? 1.2 * std::abs(level_at(t)) : std::abs(level_at(t));
}

Simulator::Simulator(const Grid& g, std::vector<double> diffusivities, FlowSchedule flow)
    : g_(g), d_(std::move(diffusivities)), flow_(std::move(flow)), stage_(g.nx, g.ny) {
    if (d_.empty()) throw std::invalid_argument("at least one field is required");
    flow_.validate();
    c_.reserve(d_.size());
    for (std::size_t k = 0; k < d_.size(); ++k) c_.emplace_back(g.nx, g.ny);
    injected_.assign(d_.size(), 0.0);
    flux_.assign(static_cast<std::size_t>(g.nx) * g.ny, 0.0);
    residue_.assign(static_cast<std::size_t>(g.nx) * g.ny, 0.0);
    rhs_x_.assign(static_cast<std::size_t>(g.nx), 0.0);
    sol_x_.assign(static_cast<std::size_t>(g.nx), 0.0);
    work_x_.assign(static_cast<std::size_t>(5) * g.nx, 0.0);
    rhs_y_.assign(static_cast<std::size_t>(g.ny), 0.0);
    sol_y_.assign(static_cast<std::size_t>(g.ny), 0.0);
    cp_y_.assign(static_cast<std::size_t>(g.ny), 0.0);
    dp_y_.assign(static_cast<std::size_t>(g.ny), 0.0);
}

double Simulator::mass(std::size_t k) const { return c_[k].sum() * g_.dx() * g_.dy(); }

FieldDiag Simulator::diagnose(std::size_t k, double level) const {
    FieldDiag d;
    const Field& c = c_[k];
    const double da = g_.dx() * g_.dy();
    double m = 0, mx = 0, my = 0, mx2 = 0, my2 = 0, ux = 0, ux2 = 0;
    for (int j = 0; j < g_.ny; ++j) {
        for (int i = 0; i < g_.nx; ++i) {
            const double w = c(i, j) * da;
            m += w;
            mx += w * g_.xc(i);
            my += w * g_.yc(j);
            mx2 += w * g_.xc(i) * g_.xc(i);
            my2 += w * g_.yc(j) * g_.yc(j);
            const double vloc = flow_.shear ? level * (0.8 + 0.4 * g_.yc(j)) : level;
            ux += w * vloc;
            ux2 += w * vloc * vloc;
        }
    }
    d.mass = m;
    d.min = c.minimum();
    d.max = c.maximum();
    if (m > 0) {
        d.cx = mx / m;
        d.cy = my / m;
        d.variance = std::max(0.0, mx2 / m - d.cx * d.cx + my2 / m - d.cy * d.cy);
        d.ux = ux / m;
        d.uspread = std::sqrt(std::max(0.0, ux2 / m - d.ux * d.ux));
    }
    return d;
}

void Simulator::combine(const std::vector<const Field*>& parts, Field& out) {
    out.fill(0.0);
    for (const Field* p : parts)
        for (std::size_t q = 0; q < out.size(); ++q) out.data()[q] += p->data()[q];
}

double Simulator::inject(const Source& s) {
    if (s.field < 0 || static_cast<std::size_t>(s.field) >= c_.size())
        throw std::out_of_range("source field index");
    if (s.w <= 0 || s.h <= 0) throw std::invalid_argument("source region extent");
    Field& c = c_[static_cast<std::size_t>(s.field)];
    const double dx = g_.dx(), dy = g_.dy();
    const double ax0 = s.x - 0.5 * s.w, ax1 = s.x + 0.5 * s.w;
    const double ay0 = s.y - 0.5 * s.h, ay1 = s.y + 0.5 * s.h;
    double delivered = 0.0;
    for (int j = 0; j < g_.ny; ++j) {
        const double yl = g_.yc(j) - 0.5 * dy, yr = g_.yc(j) + 0.5 * dy;
        const double oy = std::max(0.0, std::min(yr, ay1) - std::max(yl, ay0));
        if (oy <= 0) continue;
        for (int i = 0; i < g_.nx; ++i) {
            const double xl = g_.xc(i) - 0.5 * dx, xr = g_.xc(i) + 0.5 * dx;
            double ox = 0.0;
            for (int sh = -1; sh <= 1; ++sh)  // periodic x images
                ox += std::max(0.0, std::min(xr, ax1 + sh) - std::max(xl, ax0 + sh));
            if (ox <= 0) continue;
            // `value` is the concentration prescribed over the region; the
            // cell-average increment is that value times the covered fraction
            // of the cell.  Mass added = value*w*h exactly.
            const double inc = s.value * (ox * oy) / (dx * dy);
            c(i, j) += inc;
            delivered += inc * dx * dy;
        }
    }
    injected_[static_cast<std::size_t>(s.field)] += delivered;
    return delivered;
}

void Simulator::build_flux(const Field& c, double level) {
    const int nx = g_.nx, ny = g_.ny;
    for (int j = 0; j < ny; ++j) {
        const double v = flow_.shear ? level * (0.8 + 0.4 * g_.yc(j)) : level;
        for (int i = 0; i < nx; ++i)
            flux_[static_cast<std::size_t>(j) * nx + i] = v * face_x(c, i, j, nx, v);
    }
}

void Simulator::advect(Field& c, double level, double h) {
    const double vmax = flow_.shear ? 1.2 * std::abs(level) : std::abs(level);
    if (vmax <= 0.0 || h <= 0.0) return;
    const int nx = g_.nx, ny = g_.ny;
    const double dx = g_.dx();
    int n = static_cast<int>(std::ceil(vmax * h / (0.5 * dx)));
    n = std::max(n, 1);
    const double hs = h / n;
    for (int k = 0; k < n; ++k) {
        // SSP-RK2 (Heun) on c_t = -(F_{i+1/2} - F_{i-1/2})/dx.
        build_flux(c, level);
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                const std::size_t q = static_cast<std::size_t>(j) * nx + i;
                const int il = wrap(i - 1, nx);
                residue_[q] = -(flux_[q] - flux_[static_cast<std::size_t>(j) * nx + il]) / dx;
                stage_(i, j) = c(i, j) + hs * residue_[q];
            }
        build_flux(stage_, level);
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                const std::size_t q = static_cast<std::size_t>(j) * nx + i;
                const int il = wrap(i - 1, nx);
                const double res2 = -(flux_[q] - flux_[static_cast<std::size_t>(j) * nx + il]) / dx;
                c(i, j) += 0.5 * hs * (residue_[q] + res2);
            }
    }
}

void Simulator::diffuse_x(Field& c, double d, double h) {
    if (d <= 0.0 || h <= 0.0) return;
    const double a = d * h / (g_.dx() * g_.dx());
    const int nx = g_.nx;
    if (pfac_n_ != nx || std::abs(pfac_a_ - a) > 1e-15 * std::max(1.0, a)) {
        periodic_factor(pfac_, nx, a, dp_per_);
        pfac_a_ = a;
        pfac_n_ = nx;
    }
    for (int j = 0; j < g_.ny; ++j) {
        for (int i = 0; i < nx; ++i) rhs_x_[static_cast<std::size_t>(i)] = c(i, j);
        solve_periodic(pfac_, rhs_x_, sol_x_.data(), dp_per_, work_x_);
        for (int i = 0; i < nx; ++i) c(i, j) = sol_x_[static_cast<std::size_t>(i)];
    }
}

void Simulator::diffuse_y(Field& c, double d, double h) {
    if (d <= 0.0 || h <= 0.0) return;
    const double a = d * h / (g_.dy() * g_.dy());
    const int ny = g_.ny;
    for (int i = 0; i < g_.nx; ++i) {
        for (int j = 0; j < ny; ++j) rhs_y_[static_cast<std::size_t>(j)] = c(i, j);
        solve_neumann(ny, a, rhs_y_, sol_y_.data(), cp_y_.data(), dp_y_.data());
        for (int j = 0; j < ny; ++j) c(i, j) = sol_y_[static_cast<std::size_t>(j)];
    }
}

void Simulator::diffuse(Field& c, double d, double h) {
    // Symmetric LOD: x(h/2) - y(h) - x(h/2), second order in time.
    diffuse_x(c, d, 0.5 * h);
    diffuse_y(c, d, h);
    diffuse_x(c, d, 0.5 * h);
}

void Simulator::step(double t, double dt) {
    if (dt <= 0) return;
    double t0 = t, remaining = dt;
    for (int guard = 0; guard < 1000 && remaining > 1e-15; ++guard) {
        const std::size_t seg = flow_.segment(t0 + 1e-12);
        double tend = (seg + 1 < flow_.times.size()) ? flow_.times[seg + 1] : (t0 + remaining);
        if (tend > t0 + remaining) tend = t0 + remaining;
        const double h = tend - t0;
        if (h <= 0) break;
        const double level = flow_.levels[seg];
        for (std::size_t k = 0; k < c_.size(); ++k) {
            advect(c_[k], level, 0.5 * h);
            diffuse(c_[k], d_[k], h);
            advect(c_[k], level, 0.5 * h);
        }
        t0 = tend;
        remaining -= h;
    }
}

double sample_point(const Grid& g, const Field& c, double x, double y) {
    x -= std::floor(x);
    double fy = y * g.ny - 0.5;
    fy = std::max(0.0, std::min(fy, g.ny - 1.0));
    const int j0 = static_cast<int>(std::floor(fy));
    const int j1 = std::min(j0 + 1, g.ny - 1);
    const double wy = fy - j0;
    const double fx = x * g.nx - 0.5;
    const int i0 = static_cast<int>(std::floor(fx));
    const double wx = fx - i0;
    const int ia = wrap(i0, g.nx), ib = wrap(i0 + 1, g.nx);
    const double a = c(ia, j0) * (1 - wx) + c(ib, j0) * wx;
    const double b = c(ia, j1) * (1 - wx) + c(ib, j1) * wx;
    return a * (1 - wy) + b * wy;
}

double sample_point(const Grid& g, const std::vector<const Field*>& parts, double x, double y) {
    double s = 0;
    for (const Field* p : parts) s += sample_point(g, *p, x, y);
    return s;
}

RegionSample region_sample(const Grid& g, const Field& c1, const Field& c2, const Region& r,
                           double t, double floor, const FlowSchedule* flow) {
    RegionSample s;
    s.t = t;
    const double dx = g.dx(), dy = g.dy();
    double area = 0, part_area = 0, comp_area = 0, s1 = 0, s2 = 0, w1 = 0, w2 = 0, bc = 0;
    double m1 = 0, m2 = 0, x1 = 0, y1 = 0, x2 = 0, y2 = 0, maxtot = 0;
    double v1 = 0, v1sq = 0, v2 = 0, v2sq = 0, contrast = 0;
    for (int j = 0; j < g.ny; ++j) {
        const double yl = g.yc(j) - 0.5 * dy, yr = g.yc(j) + 0.5 * dy;
        const double oy = std::max(0.0, std::min(yr, r.y1) - std::max(yl, r.y0));
        if (oy <= 0) continue;
        for (int i = 0; i < g.nx; ++i) {
            const double xl = g.xc(i) - 0.5 * dx, xr = g.xc(i) + 0.5 * dx;
            double ox = 0.0;
            for (int sh = -1; sh <= 1; ++sh)
                ox += std::max(0.0, std::min(xr, r.x1 + sh) - std::max(xl, r.x0 + sh));
            if (ox <= 0) continue;
            const double a = ox * oy;
            const double a1 = c1(i, j), a2 = c2(i, j);
            const double tot = a1 + a2;
            area += a;
            s1 += a1 * a;
            s2 += a2 * a;
            bc += 2.0 * std::sqrt(std::max(0.0, a1 * a2)) * a;
            maxtot = std::max(maxtot, tot);
            m1 += a1 * a;
            m2 += a2 * a;
            x1 += g.xc(i) * a1 * a;
            y1 += g.yc(j) * a1 * a;
            x2 += g.xc(i) * a2 * a;
            y2 += g.yc(j) * a2 * a;
            const double diff = a1 - a2;
            contrast += diff * diff * a;
            if (flow) {
                const double vloc = flow->vx(g.yc(j), t);
                v1 += a1 * a * vloc;
                v1sq += a1 * a * vloc * vloc;
                v2 += a2 * a * vloc;
                v2sq += a2 * a * vloc * vloc;
            }
            if (tot >= floor) {
                part_area += a;
                w1 += a1 * a;
                w2 += a2 * a;
                const double local = a1 / tot;
                if (local >= r.ratio_lo && local <= r.ratio_hi) comp_area += a;
            }
        }
    }
    if (area <= 0) return s;
    s.valid = true;
    s.mean_total = (s1 + s2) / area;
    s.max_total = maxtot;
    s.coverage = part_area / area;
    s.compliant_area = comp_area / area;
    if (w1 + w2 > 0) s.ratio = w1 / (w1 + w2);
    s.c1_area = s1;
    s.c2_area = s2;
    s.contrast = std::sqrt(contrast / area);
    if (flow) {
        if (s1 > 0) {
            s.c1_speed = v1 / s1;
            s.c1_spread = std::sqrt(std::max(0.0, v1sq / s1 - s.c1_speed * s.c1_speed));
        }
        if (s2 > 0) {
            s.c2_speed = v2 / s2;
            s.c2_spread = std::sqrt(std::max(0.0, v2sq / s2 - s.c2_speed * s.c2_speed));
        }
    }
    if (s1 > 0 && s2 > 0) {
        s.bc = bc / (s1 + s2);
        if (m1 > 0) {
            s.c1x = x1 / m1;
            s.c1y = y1 / m1;
        }
        if (m2 > 0) {
            s.c2x = x2 / m2;
            s.c2y = y2 / m2;
        }
        s.gap = std::hypot(s.c1x - s.c2x, s.c1y - s.c2y);
    }
    return s;
}

}  // namespace mix
