// Repaired, portable ISO C++17 crystal-plasticity creep-fatigue solver for PC-2628.
// Replaces non-portable <bits/stdc++.h>, removes unused variables and dead multi-problem
// branches, guards CLI arguments, fixes CRT parameter-grid aliasing via explicit 4D
// full-factorial indexing, decomposes damage channels, logs cap-hit rates and exact
// intra-cycle unit-damage crossings, and supports dt/RK4 convergence and ablation modes.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>

namespace {

constexpr int kN = 12;
constexpr int kPC = 2628;
constexpr double kE = 80.0;
constexpr double kLatent = 0.8;          // A_{ab} = 1 - 0.8 delta_{ab}
constexpr double kY0 = 0.06;
constexpr double kAlphaForest = 0.19;
constexpr double kAlphaIrr = 0.08;
constexpr double kSlipPrefactor = 0.002;
constexpr double kSlipExp = 8.0;
constexpr double kDefaultCap = 1.5;
constexpr double kBackHard = 0.8;
constexpr double kBackRec = 3.0;
constexpr double kIrrDislocCoeff = 0.01;
constexpr double kCreepThCoeff = 1.0e-5;
constexpr double kCreepIrrCoeff = 0.1;
constexpr double kDmgFat = 0.25;
constexpr double kDmgCreep = 0.6;
constexpr double kDmgIrr = 5.0e-5;
constexpr double kEpsAmp = 0.01;
constexpr double kBaseDt = 0.005;

struct State {
    std::array<double, kN> rho{};
    std::array<double, kN> back{};
    double ep = 0.0;
    double irr = 0.0;
};

struct Params {
    double mult = 0.6;
    double recovery = 0.8;
    double dose = 0.0;
    int hold_steps_base = 0;   // hold in units of kBaseDt (0, 50, 100, 150)
    int cycles = 2000;
    int substeps = 1;          // dt = kBaseDt / substeps
    bool use_rk4 = false;
    bool use_cap = true;
    int creep_dmg_mode = 0;    // 0: |dc| (archived), 1: max(dc,0), 2: max(dc,0)+2*max(-dc,0)
    bool include_d_irr = true;
    bool include_rho_dose = true;
    bool exact_hold_duration = false; // false reproduces archived strain(j) piecewise formula
    bool zero_load = false;
    double init_rho_override = -1.0;
};

struct Metrics {
    double peak_0 = 0.0;
    double lo_0 = 0.0;
    double peak_end = 0.0;
    double lo_end = 0.0;
    double peak_min = 1.0e300;
    double peak_max = -1.0e300;
    double irr_end = 0.0;
    double diss_end = 0.0;
    double creep_end = 0.0;
    double creep_tens_end = 0.0;
    double creep_comp_end = 0.0;
    double d_fat_end = 0.0;
    double d_cr_end = 0.0;
    double d_irr_end = 0.0;
    double damage_end = 0.0;
    int first_unit_cycle = -1;
    double first_unit_time = -1.0;
    double max_tau_over_Y = 0.0;
    std::uint64_t cap_hits = 0;
    std::uint64_t slip_evals = 0;
    double rho_mean_0 = 0.0;
    double rho_mean_end = 0.0;
    double rho_std_end = 0.0;
    double back_abs_mean_end = 0.0;
    double max_abs_sigma = 0.0;
    double strain_at_peak_0 = 0.0;
    double sigma_at_end_hold_c0 = 0.0;
    double sigma_at_start_hold_c0 = 0.0;
};

inline double archived_strain_at_u(double u, int hold_base) {
    // Matches archived solve.cpp line 118 at integer u = j in [0, 400 + hold_base).
    // Note: for exact hold duration with continuous waveform, u in [100, 100+hold_base] is flat.
    if (u < 100.0) {
        return kEpsAmp * (u * 0.01);
    }
    if (u < 100.0 + hold_base) {
        return kEpsAmp;
    }
    if (u < 300.0 + hold_base) {
        return kEpsAmp * (1.0 - (u - 100.0 - hold_base) * 0.01);
    }
    return kEpsAmp * (-1.0 + (u - 300.0 - hold_base) * 0.01);
}

struct RhsOut {
    std::array<double, kN> drho{};
    std::array<double, kN> dback{};
    double dep = 0.0;
    double dc = 0.0;
    double d_irr_rate = 0.0;
    double sigma = 0.0;
    double dep_slip = 0.0;
    double max_ratio = 0.0;
    std::uint64_t cap_hits = 0;
};

inline RhsOut eval_rhs(const State& s, const std::array<double, kN>& M,
                       const Params& p, double strain) {
    RhsOut r;
    r.sigma = p.zero_load ? 0.0 : kE * (strain - s.ep);
    const double total = std::accumulate(s.rho.begin(), s.rho.end(), 0.0);
    const double sqrt_irr = std::sqrt(std::max(0.0, s.irr));
    for (int a = 0; a < kN; ++a) {
        const double forest = std::max(0.0, total - kLatent * s.rho[a]);
        const double Y = kY0 + kAlphaForest * std::sqrt(forest) + kAlphaIrr * sqrt_irr;
        const double tau = r.sigma * M[a] - s.back[a];
        const double ratio = std::abs(tau) / Y;
        if (ratio > r.max_ratio) r.max_ratio = ratio;
        if (ratio >= kDefaultCap) ++r.cap_hits;
        const double eff_ratio = p.use_cap ? std::min(kDefaultCap, ratio) : ratio;
        const double gd = std::copysign(std::pow(eff_ratio, kSlipExp) * kSlipPrefactor, tau);
        r.dep_slip += M[a] * gd;
        const double src = p.include_rho_dose ? (p.dose * kIrrDislocCoeff) : 0.0;
        r.drho[a] = std::abs(gd) * (p.mult * std::sqrt(forest) - 10.0 * p.recovery * s.rho[a]) + src;
        r.dback[a] = kBackHard * gd - kBackRec * std::abs(gd) * s.back[a];
    }
    r.dc = p.zero_load ? 0.0 : (kCreepThCoeff * r.sigma * r.sigma * r.sigma + p.dose * kCreepIrrCoeff * r.sigma);
    r.dep = r.dep_slip + r.dc;
    r.d_irr_rate = p.dose;
    return r;
}

inline void add_scaled(State& dst, const State& base, const RhsOut& k, double h) {
    for (int a = 0; a < kN; ++a) {
        dst.rho[a] = std::max(1.0e-8, base.rho[a] + h * k.drho[a]);
        dst.back[a] = base.back[a] + h * k.dback[a];
    }
    dst.ep = base.ep + h * k.dep;
    dst.irr = base.irr + h * k.d_irr_rate;
}

struct ReplayRow {
    std::int64_t seed = 0;
    double mult = 0.0;
    double recovery = 0.0;
    double dose_rate = 0.0;
    int hold = 0;
    int first_unit_damage = -1;
    std::vector<std::array<double, 7>> history;
};

ReplayRow run_archived_replay(int shard, int idx) {
    ReplayRow row;
    row.seed = static_cast<std::int64_t>(kPC) * 1000000000LL +
               static_cast<std::int64_t>(shard) * 1000000LL + idx;
    std::mt19937_64 rng(static_cast<std::uint64_t>(row.seed));
    auto un = [&]() { return std::generate_canonical<double, 53>(rng); };

    std::array<double, kN> rho{}, M{}, back{};
    row.mult = 0.6 + 0.1 * (idx % 5);
    row.recovery = 0.8 + 0.4 * ((idx / 5) % 4);
    for (int j = 0; j < kN; ++j) {
        rho[j] = 0.02 + 0.005 * un();
        M[j] = 0.25 + 0.25 * un();
    }
    row.dose_rate = 0.0003 * shard;
    row.hold = 50 * (idx % 4);

    double ep = 0.0, irr = 0.0, damage = 0.0, creep = 0.0;
    const int cycles = 2000;
    const int st = 400 + row.hold;
    for (int c = 0; c < cycles; ++c) {
        double peak = 0.0, lo = 0.0, diss = 0.0;
        for (int j = 0; j < st; ++j) {
            const double strain = archived_strain_at_u(static_cast<double>(j), row.hold);
            const double sigma = kE * (strain - ep);
            peak = std::max(peak, sigma);
            lo = std::min(lo, sigma);
            const double total = std::accumulate(rho.begin(), rho.end(), 0.0);
            double dep = 0.0;
            const double dt = kBaseDt;
            for (int a = 0; a < kN; ++a) {
                const double forest = total - kLatent * rho[a];
                const double Y = kY0 + kAlphaForest * std::sqrt(forest) + kAlphaIrr * std::sqrt(irr);
                const double tau = sigma * M[a] - back[a];
                const double dg = dt * std::copysign(std::pow(std::min(kDefaultCap, std::abs(tau) / Y), kSlipExp) * kSlipPrefactor, tau);
                dep += M[a] * dg;
                rho[a] = std::max(1.0e-8, rho[a] + std::abs(dg) * (row.mult * std::sqrt(forest) - 10.0 * row.recovery * rho[a]) + row.dose_rate * dt * kIrrDislocCoeff);
                back[a] += kBackHard * dg - kBackRec * std::abs(dg) * back[a];
            }
            const double dc = dt * (kCreepThCoeff * std::pow(sigma, 3) + row.dose_rate * kCreepIrrCoeff * sigma);
            ep += dep + dc;
            creep += std::abs(dc);
            irr += dt * row.dose_rate;
            diss += std::abs(dep * sigma);
            damage += kDmgFat * std::abs(dep * sigma) + kDmgCreep * std::abs(dc) + irr * dt * kDmgIrr;
            if (damage >= 1.0 && row.first_unit_damage < 0) row.first_unit_damage = c + 1;
        }
        if (c < 10 || c % 10 == 0) {
            row.history.push_back({static_cast<double>(c), peak, lo, irr, diss, creep, damage});
        }
    }
    return row;
}

Metrics simulate(const Params& p, const std::array<double, kN>& rho0,
                 const std::array<double, kN>& M) {
    State s;
    s.rho = rho0;
    Metrics m;
    m.rho_mean_0 = std::accumulate(rho0.begin(), rho0.end(), 0.0) / kN;

    const double dt = kBaseDt / p.substeps;
    const int st = (400 + p.hold_steps_base) * p.substeps;
    double damage = 0.0;
    double t = 0.0;
    std::uint64_t step_idx = 0;

    for (int c = 0; c < p.cycles; ++c) {
        double peak = -1.0e300;
        double lo = 1.0e300;
        double diss = 0.0;
        for (int j = 0; j < st; ++j) {
            const double u = static_cast<double>(j) / static_cast<double>(p.substeps);
            const double u_next = static_cast<double>(j + 1) / static_cast<double>(p.substeps);
            const double strain = p.zero_load ? 0.0 : archived_strain_at_u(u, p.hold_steps_base);
            const double strain_mid = p.zero_load ? 0.0 : archived_strain_at_u(0.5 * (u + u_next), p.hold_steps_base);
            const double strain_next = p.zero_load ? 0.0 : archived_strain_at_u(u_next, p.hold_steps_base);
            // Optional exact_hold_duration uses midpoint trapezoid rule; archived uses left-endpoint u.
            const double eval_strain = p.exact_hold_duration ? strain_mid : strain;

            double sigma = 0.0, dep_slip_dt = 0.0, dc_dt = 0.0;
            if (!p.use_rk4) {
                const RhsOut k1 = eval_rhs(s, M, p, eval_strain);
                sigma = k1.sigma;
                dep_slip_dt = k1.dep_slip * dt;
                dc_dt = k1.dc * dt;
                if (k1.max_ratio > m.max_tau_over_Y) m.max_tau_over_Y = k1.max_ratio;
                m.cap_hits += k1.cap_hits;
                m.slip_evals += kN;
                add_scaled(s, s, k1, dt);
            } else {
                const RhsOut k1 = eval_rhs(s, M, p, strain);
                State s2; add_scaled(s2, s, k1, 0.5 * dt);
                const RhsOut k2 = eval_rhs(s2, M, p, strain_mid);
                State s3; add_scaled(s3, s, k2, 0.5 * dt);
                const RhsOut k3 = eval_rhs(s3, M, p, strain_mid);
                State s4; add_scaled(s4, s, k3, dt);
                const RhsOut k4 = eval_rhs(s4, M, p, strain_next);
                sigma = k1.sigma;
                if (k1.max_ratio > m.max_tau_over_Y) m.max_tau_over_Y = k1.max_ratio;
                m.cap_hits += k1.cap_hits;
                m.slip_evals += kN;
                for (int a = 0; a < kN; ++a) {
                    s.rho[a] = std::max(1.0e-8, s.rho[a] + (dt / 6.0) * (k1.drho[a] + 2.0 * k2.drho[a] + 2.0 * k3.drho[a] + k4.drho[a]));
                    s.back[a] += (dt / 6.0) * (k1.dback[a] + 2.0 * k2.dback[a] + 2.0 * k3.dback[a] + k4.dback[a]);
                }
                dep_slip_dt = (dt / 6.0) * (k1.dep_slip + 2.0 * k2.dep_slip + 2.0 * k3.dep_slip + k4.dep_slip);
                dc_dt = (dt / 6.0) * (k1.dc + 2.0 * k2.dc + 2.0 * k3.dc + k4.dc);
                s.ep += dep_slip_dt + dc_dt;
                s.irr += (dt / 6.0) * (k1.d_irr_rate + 2.0 * k2.d_irr_rate + 2.0 * k3.d_irr_rate + k4.d_irr_rate);
            }

            if (c == 0) {
                if (j == 100 * p.substeps) m.sigma_at_start_hold_c0 = sigma;
                if (j == (100 + p.hold_steps_base) * p.substeps) m.sigma_at_end_hold_c0 = sigma;
            }
            if (sigma > peak) peak = sigma;
            if (sigma < lo) lo = sigma;
            if (std::abs(sigma) > m.max_abs_sigma) m.max_abs_sigma = std::abs(sigma);

            t += dt;
            ++step_idx;
            if (dc_dt >= 0.0) m.creep_tens_end += dc_dt;
            else m.creep_comp_end += -dc_dt;
            m.creep_end += std::abs(dc_dt);

            const double df_inc = kDmgFat * std::abs(dep_slip_dt * sigma);
            double dc_inc = 0.0;
            if (p.creep_dmg_mode == 0) dc_inc = kDmgCreep * std::abs(dc_dt);
            else if (p.creep_dmg_mode == 1) dc_inc = kDmgCreep * std::max(0.0, dc_dt);
            else dc_inc = kDmgCreep * (std::max(0.0, dc_dt) + 2.0 * std::max(0.0, -dc_dt));
            const double di_inc = p.include_d_irr ? (s.irr * dt * kDmgIrr) : 0.0;

            m.d_fat_end += df_inc;
            m.d_cr_end += dc_inc;
            m.d_irr_end += di_inc;
            diss += std::abs(dep_slip_dt * sigma);

            const double prev_damage = damage;
            damage += df_inc + dc_inc + di_inc;
            if (damage >= 1.0 && m.first_unit_cycle < 0) {
                m.first_unit_cycle = c + 1;
                const double frac = (damage > prev_damage) ? ((1.0 - prev_damage) / (damage - prev_damage)) : 1.0;
                m.first_unit_time = (t - dt) + frac * dt;
            }
        }
        if (c == 0) { m.peak_0 = peak; m.lo_0 = lo; }
        if (peak < m.peak_min) m.peak_min = peak;
        if (peak > m.peak_max) m.peak_max = peak;
        m.peak_end = peak;
        m.lo_end = lo;
        m.diss_end = diss;
    }

    (void)step_idx;
    m.irr_end = s.irr;
    m.damage_end = damage;
    m.rho_mean_end = std::accumulate(s.rho.begin(), s.rho.end(), 0.0) / kN;
    double var = 0.0, bsum = 0.0;
    for (int a = 0; a < kN; ++a) {
        const double d = s.rho[a] - m.rho_mean_end;
        var += d * d;
        bsum += std::abs(s.back[a]);
    }
    m.rho_std_end = std::sqrt(var / kN);
    m.back_abs_mean_end = bsum / kN;
    return m;
}

std::pair<std::array<double, kN>, std::array<double, kN>> draw_init(std::uint64_t seed) {
    std::mt19937_64 rng(seed);
    auto un = [&]() { return std::generate_canonical<double, 53>(rng); };
    std::array<double, kN> rho{}, M{};
    for (int a = 0; a < kN; ++a) {
        rho[a] = 0.02 + 0.005 * un();
        M[a] = 0.25 + 0.25 * un();
    }
    return {rho, M};
}

void write_metrics_json(std::ostream& o, const Metrics& m) {
    o << std::setprecision(15)
      << "\"peak_0\":" << m.peak_0
      << ",\"lo_0\":" << m.lo_0
      << ",\"peak_end\":" << m.peak_end
      << ",\"lo_end\":" << m.lo_end
      << ",\"peak_min\":" << m.peak_min
      << ",\"peak_max\":" << m.peak_max
      << ",\"irr_end\":" << m.irr_end
      << ",\"diss_end\":" << m.diss_end
      << ",\"creep_end\":" << m.creep_end
      << ",\"creep_tens_end\":" << m.creep_tens_end
      << ",\"creep_comp_end\":" << m.creep_comp_end
      << ",\"d_fat_end\":" << m.d_fat_end
      << ",\"d_cr_end\":" << m.d_cr_end
      << ",\"d_irr_end\":" << m.d_irr_end
      << ",\"damage_end\":" << m.damage_end
      << ",\"first_unit_cycle\":" << m.first_unit_cycle
      << ",\"first_unit_time\":" << m.first_unit_time
      << ",\"max_tau_over_Y\":" << m.max_tau_over_Y
      << ",\"cap_hits\":" << m.cap_hits
      << ",\"slip_evals\":" << m.slip_evals
      << ",\"rho_mean_0\":" << m.rho_mean_0
      << ",\"rho_mean_end\":" << m.rho_mean_end
      << ",\"rho_std_end\":" << m.rho_std_end
      << ",\"back_abs_mean_end\":" << m.back_abs_mean_end
      << ",\"max_abs_sigma\":" << m.max_abs_sigma
      << ",\"sigma_at_start_hold_c0\":" << m.sigma_at_start_hold_c0
      << ",\"sigma_at_end_hold_c0\":" << m.sigma_at_end_hold_c0;
}

int parse_int(const char* s, const char* name) {
    char* end = nullptr;
    long v = std::strtol(s, &end, 10);
    if (!s || *s == '\0' || (end && *end != '\0')) {
        std::cerr << "Invalid integer for " << name << ": " << (s ? s : "(null)") << "\n";
        std::exit(2);
    }
    return static_cast<int>(v);
}

} // namespace

int main(int argc, char** argv) {
    std::string mode = "replay";
    std::string out_path;
    int shard = 0;
    int reps = 128;
    int cycles = 2000;
    int n_threads_note = 1;
    (void)n_threads_note;

    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--mode") == 0 && i + 1 < argc) {
            mode = argv[++i];
        } else if (std::strcmp(argv[i], "--out") == 0 && i + 1 < argc) {
            out_path = argv[++i];
        } else if (std::strcmp(argv[i], "--shard") == 0 && i + 1 < argc) {
            shard = parse_int(argv[++i], "--shard");
        } else if (std::strcmp(argv[i], "--reps") == 0 && i + 1 < argc) {
            reps = parse_int(argv[++i], "--reps");
        } else if (std::strcmp(argv[i], "--cycles") == 0 && i + 1 < argc) {
            cycles = parse_int(argv[++i], "--cycles");
        } else {
            std::cerr << "Unknown or incomplete argument: " << argv[i] << "\n";
            return 2;
        }
    }
    if (out_path.empty()) {
        std::cerr << "Usage: solve_fixed --mode <replay|factorial|convergence|variants|zero_load> --out <file> [--shard 0..3] [--reps 128] [--cycles 2000]\n";
        return 2;
    }

    std::ofstream out(out_path);
    if (!out) {
        std::cerr << "Failed to open output: " << out_path << "\n";
        return 3;
    }

    if (mode == "replay") {
        if (shard < 0 || shard > 3 || reps < 1 || reps > 128) {
            std::cerr << "Invalid shard or reps\n";
            return 2;
        }
        out << "{\"pc\":2628,\"mode\":\"replay\",\"shard\":" << shard << ",\"target\":" << reps << ",\"replicas\":[";
        for (int i = 0; i < reps; ++i) {
            const ReplayRow r = run_archived_replay(shard, i);
            if (i) out << ",";
            out << std::setprecision(10)
                << "{\"seed\":" << r.seed
                << ",\"multiplication\":" << r.mult
                << ",\"recovery\":" << r.recovery
                << ",\"dose_rate\":" << r.dose_rate
                << ",\"hold\":" << r.hold
                << ",\"history\":[";
            for (std::size_t k = 0; k < r.history.size(); ++k) {
                if (k) out << ",";
                out << "[";
                for (int q = 0; q < 7; ++q) {
                    if (q) out << ",";
                    out << r.history[k][q];
                }
                out << "]";
            }
            out << "],\"first_unit_damage\":" << r.first_unit_damage << "}";
        }
        out << "]}\n";
    } else if (mode == "factorial") {
        // Unconfounded 5 x 4 x 4 x 4 = 320-cell full factorial (fixed common-random-number seed basis)
        const std::array<double, 5> mults{0.6, 0.7, 0.8, 0.9, 1.0};
        const std::array<double, 4> recs{0.8, 1.2, 1.6, 2.0};
        const std::array<int, 4> holds{0, 50, 100, 150};
        const std::array<double, 4> doses{0.0, 0.0003, 0.0006, 0.0009};

        auto [rho0, M] = draw_init(2628000000000ULL);
        out << "{\"pc\":2628,\"mode\":\"factorial\",\"cycles\":" << cycles
            << ",\"cells\":320,\"seed\":2628000000000,\"rows\":[";
        int idx = 0;
        for (int im = 0; im < 5; ++im) {
            for (int ir = 0; ir < 4; ++ir) {
                for (int ih = 0; ih < 4; ++ih) {
                    for (int id = 0; id < 4; ++id) {
                        Params p;
                        p.mult = mults[im];
                        p.recovery = recs[ir];
                        p.hold_steps_base = holds[ih];
                        p.dose = doses[id];
                        p.cycles = cycles;
                        const Metrics m = simulate(p, rho0, M);
                        if (idx++) out << ",";
                        out << "{\"mult\":" << p.mult
                            << ",\"recovery\":" << p.recovery
                            << ",\"hold\":" << p.hold_steps_base
                            << ",\"dose_rate\":" << p.dose
                            << ",\"in_archive\":" << (((im + ir) % 4 == ih) ? "true" : "false")
                            << ",";
                        write_metrics_json(out, m);
                        out << "}";
                    }
                }
            }
        }
        out << "]}\n";
    } else if (mode == "convergence") {
        // Test dt refinement (Euler 1x,2x,4x,8x) and RK4 (1x,4x) on 4 extreme cells.
        struct Case { const char* name; double mult, rec, dose; int hold; };
        const std::array<Case, 4> cases{{
            {"soft_d0_h0", 0.6, 2.0, 0.0, 0},
            {"hard_d0_h150", 1.0, 0.8, 0.0, 150},
            {"soft_d3_h150", 0.6, 2.0, 0.0009, 150},
            {"hard_d3_h150", 1.0, 0.8, 0.0009, 150}
        }};
        auto [rho0, M] = draw_init(2628000000000ULL);
        out << "{\"pc\":2628,\"mode\":\"convergence\",\"cycles\":" << cycles << ",\"rows\":[";
        int idx = 0;
        for (const auto& cs : cases) {
            for (int rk = 0; rk < 2; ++rk) {
                const std::vector<int> subs = rk ? std::vector<int>{1, 4} : std::vector<int>{1, 2, 4, 8};
                for (int sub : subs) {
                    Params p;
                    p.mult = cs.mult;
                    p.recovery = cs.rec;
                    p.dose = cs.dose;
                    p.hold_steps_base = cs.hold;
                    p.cycles = cycles;
                    p.substeps = sub;
                    p.use_rk4 = (rk == 1);
                    const Metrics m = simulate(p, rho0, M);
                    if (idx++) out << ",";
                    out << "{\"case\":\"" << cs.name
                        << "\",\"scheme\":\"" << (rk ? "rk4" : "euler")
                        << "\",\"substeps\":" << sub
                        << ",\"dt\":" << std::setprecision(10) << (kBaseDt / sub) << ",";
                    write_metrics_json(out, m);
                    out << "}";
                }
            }
        }
        out << "]}\n";
    } else if (mode == "variants") {
        // Controlled physics ablations on 4 representative cells x 7 model variants.
        struct Case { const char* name; double mult, rec, dose; int hold; };
        const std::array<Case, 4> cases{{
            {"soft_d0_h150", 0.6, 2.0, 0.0, 150},
            {"hard_d0_h150", 1.0, 0.8, 0.0, 150},
            {"soft_d3_h150", 0.6, 2.0, 0.0009, 150},
            {"hard_d3_h150", 1.0, 0.8, 0.0009, 150}
        }};
        const std::array<const char*, 7> vars{{
            "archived", "uncapped", "tensile_creep_only",
            "compressive_2x", "no_d_irr", "no_rho_dose", "exact_hold_midpoint"
        }};
        auto [rho0, M] = draw_init(2628000000000ULL);
        out << "{\"pc\":2628,\"mode\":\"variants\",\"cycles\":" << cycles << ",\"rows\":[";
        int idx = 0;
        for (const auto& cs : cases) {
            for (const char* v : vars) {
                Params p;
                p.mult = cs.mult;
                p.recovery = cs.rec;
                p.dose = cs.dose;
                p.hold_steps_base = cs.hold;
                p.cycles = cycles;
                if (std::strcmp(v, "uncapped") == 0) p.use_cap = false;
                else if (std::strcmp(v, "tensile_creep_only") == 0) p.creep_dmg_mode = 1;
                else if (std::strcmp(v, "compressive_2x") == 0) p.creep_dmg_mode = 2;
                else if (std::strcmp(v, "no_d_irr") == 0) p.include_d_irr = false;
                else if (std::strcmp(v, "no_rho_dose") == 0) p.include_rho_dose = false;
                else if (std::strcmp(v, "exact_hold_midpoint") == 0) p.exact_hold_duration = true;
                const Metrics m = simulate(p, rho0, M);
                if (idx++) out << ",";
                out << "{\"case\":\"" << cs.name << "\",\"variant\":\"" << v << "\",";
                write_metrics_json(out, m);
                out << "}";
            }
        }
        out << "]}\n";
    } else if (mode == "zero_load") {
        // Verify zero-load unit-damage crossing against exact discrete quadrature theorem.
        auto [rho0, M] = draw_init(2628000000000ULL);
        out << "{\"pc\":2628,\"mode\":\"zero_load\",\"cycles\":" << cycles << ",\"rows\":[";
        int idx = 0;
        for (int sh = 1; sh <= 3; ++sh) {
            for (int h : {0, 50, 100, 150}) {
                Params p;
                p.dose = 0.0003 * sh;
                p.hold_steps_base = h;
                p.cycles = cycles;
                p.zero_load = true;
                const Metrics m = simulate(p, rho0, M);
                if (idx++) out << ",";
                out << "{\"dose_rate\":" << p.dose << ",\"hold\":" << h << ",";
                write_metrics_json(out, m);
                out << "}";
            }
        }
        out << "]}\n";
    } else {
        std::cerr << "Unknown mode: " << mode << "\n";
        return 2;
    }

    if (!out) {
        std::cerr << "Write failed\n";
        return 3;
    }
    return 0;
}
