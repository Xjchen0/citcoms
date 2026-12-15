/*
 *~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 *
 * ASPECT-compatible Material Models for CitcomS C++17:
 *   1. 1D Hydrostatic / Adiabatic reference state (P_adi [Pa], T_adi [K])
 *   2. Steinberger & Calderwood (2006) radial + lateral viscosity & 3D Drucker-Prager
 *   3. Visco-Plastic SI rheology (Diffusion, Dislocation, Composite, Minimum,
 *      Frank-Kamenetskii, Peierls approx/exact, 3D Drucker-Prager, Stress Limiter,
 *      multi-composition averaging, smooth P-T Clapeyron phase transitions,
 *      and optional strain weakening)
 *   4. Perple_X 2D (T, P) thermodynamic lookup table EOS (density/buoyancy,
 *      thermal expansivity, heat capacity, optional enthalpy latent heat)
 *
 * Algorithms and formulations adapted from ASPECT (GPL-2.0-or-later):
 *   - Steinberger & Calderwood (2006), Geophys. J. Int., 167, 1461-1481
 *   - Kronbichler et al. (2012), Heister et al. (2017), Glerum et al. (2018)
 *   - Hirth & Kohlstedt (2003), Billen & Hirth (2007), Thieulot (2011)
 *
 *~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <mpi.h>

#include "element_definitions.h"
#include "global_defs.h"
#include "material_models.h"
#include "parsing.h"

/* Undefine legacy min/max macros from global_defs.h inside this C++17 unit */
#ifdef min
#undef min
#endif
#ifdef max
#undef max
#endif

/* Existing CitcomS functions */
void myerror(struct All_variables *E, const char *message);
void strain_rate_2_inv(struct All_variables *E, int m, float *EEDOT, int SQRT);
void return_horiz_ave_f(struct All_variables *E, float **A, float *H);
void viscy_from_element_to_nodes(struct All_variables *E, float **Eviscy, float **viscy, int lev);

namespace {

constexpr double kGasConstant = 8.31446261815324; /* J / (mol * K) */
constexpr double kDegToRad = 3.14159265358979323846 / 180.0;
constexpr double kMaxSingleMechVisc = 1.0e150;    /* Prevents overflow in harmonic combinations */
constexpr double kMinTempK = 10.0;                /* Safe lower bound on T [K] to avoid div-by-0 */

enum ViscAvgScheme {
    AVG_HARMONIC = 0,
    AVG_ARITHMETIC = 1,
    AVG_GEOMETRIC = 2,
    AVG_MAX_COMP = 3
};

enum VpFlowLaw {
    VP_FLOW_COMPOSITE = 0,
    VP_FLOW_DIFFUSION = 1,
    VP_FLOW_DISLOCATION = 2,
    VP_FLOW_MINIMUM = 3,
    VP_FLOW_FRANK_KAMENETSKII = 4
};

enum VpYieldMechanism {
    VP_YIELD_DRUCKER = 0,
    VP_YIELD_LIMITER = 1,
    VP_YIELD_NONE = 2
};

enum VpPeierlsMode {
    VP_PEIERLS_OFF = 0,
    VP_PEIERLS_APPROX = 1,
    VP_PEIERLS_EXACT = 2
};

/* ---------- String & MPI File Utilities ---------- */

std::string trim_copy(const std::string &s) {
    size_t a = 0;
    while (a < s.size() && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
    size_t b = s.size();
    while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
    return s.substr(a, b - a);
}

std::string to_lower_copy(std::string s) {
    for (char &c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return s;
}

std::string strip_quotes(const std::string &s) {
    std::string t = trim_copy(s);
    if (t.size() >= 2 && ((t.front() == '"' && t.back() == '"') ||
                          (t.front() == '\'' && t.back() == '\''))) {
        return t.substr(1, t.size() - 2);
    }
    return t;
}

std::vector<std::string> split_delim(const std::string &s, char delim) {
    std::vector<std::string> out;
    std::stringstream ss(s);
    std::string item;
    while (std::getline(ss, item, delim)) {
        std::string t = trim_copy(item);
        if (!t.empty()) out.push_back(t);
    }
    return out;
}

std::vector<double> parse_double_list(const std::string &s) {
    std::vector<double> out;
    for (const auto &tok : split_delim(s, ',')) {
        out.push_back(std::stod(tok));
    }
    return out;
}

/* Parse a 2D [composition][phase] parameter string:
 *   Compositions are separated by ','
 *   Phases within a composition are separated by '|'
 *   A single composition entry broadcasts to all compositions;
 *   A single phase entry broadcasts to all phases of that composition.
 */
std::vector<std::vector<double>> parse_comp_phase_table(const std::string &raw,
                                                        int n_comps,
                                                        int n_phases,
                                                        double fallback_val,
                                                        const char *param_name,
                                                        struct All_variables *E) {
    std::vector<std::vector<double>> table(static_cast<size_t>(n_comps),
                                           std::vector<double>(static_cast<size_t>(n_phases), fallback_val));
    std::string trimmed = trim_copy(raw);
    if (trimmed.empty()) return table;

    std::vector<std::string> comp_tokens = split_delim(trimmed, ',');
    if (comp_tokens.empty()) return table;

    if (static_cast<int>(comp_tokens.size()) != 1 &&
        static_cast<int>(comp_tokens.size()) < n_comps) {
        char msg[512];
        std::snprintf(msg, sizeof(msg),
                      "Material model parameter '%s' has %zu composition entries, expected 1 or %d",
                      param_name, comp_tokens.size(), n_comps);
        myerror(E, msg);
    }

    for (int c = 0; c < n_comps; ++c) {
        const std::string &ctok = (comp_tokens.size() == 1) ? comp_tokens[0] : comp_tokens[static_cast<size_t>(c)];
        std::vector<std::string> phase_tokens = split_delim(ctok, '|');
        if (phase_tokens.empty()) {
            char msg[512];
            std::snprintf(msg, sizeof(msg), "Empty phase list in parameter '%s'", param_name);
            myerror(E, msg);
        }
        if (static_cast<int>(phase_tokens.size()) != 1 &&
            static_cast<int>(phase_tokens.size()) != n_phases) {
            char msg[512];
            std::snprintf(msg, sizeof(msg),
                          "Material model parameter '%s' comp %d has %zu phase entries, expected 1 or %d",
                          param_name, c, phase_tokens.size(), n_phases);
            myerror(E, msg);
        }
        for (int p = 0; p < n_phases; ++p) {
            const std::string &ptok = (phase_tokens.size() == 1) ? phase_tokens[0] : phase_tokens[static_cast<size_t>(p)];
            table[static_cast<size_t>(c)][static_cast<size_t>(p)] = std::stod(ptok);
        }
    }
    return table;
}

/* Rank-0 file read + MPI_Bcast to all ranks in E->parallel.world */
std::string read_and_broadcast_file(const std::string &filename, struct All_variables *E) {
    std::string content;
    long long len = -1;
    if (E->parallel.me == 0) {
        std::ifstream ifs(filename, std::ios::in | std::ios::binary);
        if (ifs.good()) {
            std::ostringstream oss;
            oss << ifs.rdbuf();
            content = oss.str();
            len = static_cast<long long>(content.size());
        }
    }
    MPI_Bcast(&len, 1, MPI_LONG_LONG, 0, E->parallel.world);
    if (len < 0) {
        char msg[512];
        std::snprintf(msg, sizeof(msg),
                      "Material model error: cannot open required data file '%s'",
                      filename.c_str());
        myerror(E, msg);
    }
    if (E->parallel.me != 0) {
        content.resize(static_cast<size_t>(len));
    }
    if (len > 0) {
        /* Chunked broadcast in case a Perple_X file exceeds 2GB (unlikely, ~6MB typical) */
        const size_t chunk = 1u << 28;
        size_t offset = 0;
        while (offset < static_cast<size_t>(len)) {
            int count = static_cast<int>(std::min(chunk, static_cast<size_t>(len) - offset));
            MPI_Bcast(&content[offset], count, MPI_CHAR, 0, E->parallel.world);
            offset += static_cast<size_t>(count);
        }
    }
    return content;
}

/* ---------- 1D Depth Lookup Table (Steinberger radial & lateral) ---------- */

class DepthTable1D {
public:
    bool load_from_file(const std::string &filename, bool log_interpolate, struct All_variables *E) {
        log_interp_ = log_interpolate;
        std::string text = read_and_broadcast_file(filename, E);
        std::istringstream iss(text);
        std::string line;
        std::vector<std::pair<double, double>> pairs; /* (depth_m, value) */

        while (std::getline(iss, line)) {
            std::string t = trim_copy(line);
            if (t.empty() || t[0] == '#') continue;
            std::istringstream ls(t);
            double val = 0.0, depth_km = 0.0;
            if (!(ls >> val >> depth_km)) continue;
            if (!std::isfinite(val) || !std::isfinite(depth_km)) continue;
            pairs.emplace_back(depth_km * 1000.0, val);
        }
        if (pairs.empty()) {
            char msg[512];
            std::snprintf(msg, sizeof(msg),
                          "Material model error: no valid (value, depth_km) rows in '%s'",
                          filename.c_str());
            myerror(E, msg);
        }
        std::sort(pairs.begin(), pairs.end(),
                  [](const std::pair<double, double> &a, const std::pair<double, double> &b) {
                      return a.first < b.first;
                  });
        depths_.clear();
        values_.clear();
        log_values_.clear();
        depths_.reserve(pairs.size());
        values_.reserve(pairs.size());
        log_values_.reserve(pairs.size());
        for (const auto &kv : pairs) {
            if (!depths_.empty() && std::fabs(kv.first - depths_.back()) < 1e-9) {
                /* Deduplicate identical depth rows by keeping the latest */
                values_.back() = kv.second;
                if (log_interp_) log_values_.back() = std::log(std::max(kv.second, 1e-300));
                continue;
            }
            depths_.push_back(kv.first);
            values_.push_back(kv.second);
            if (log_interp_) log_values_.push_back(std::log(std::max(kv.second, 1e-300)));
        }
        return !depths_.empty();
    }

    double evaluate(double depth_m) const {
        if (depths_.empty()) return 1.0;
        if (depth_m <= depths_.front()) return values_.front();
        if (depth_m >= depths_.back()) return values_.back();

        auto it = std::upper_bound(depths_.begin(), depths_.end(), depth_m);
        size_t i1 = static_cast<size_t>(it - depths_.begin());
        size_t i0 = i1 - 1;
        double d0 = depths_[i0];
        double d1 = depths_[i1];
        double w = (d1 > d0) ? ((depth_m - d0) / (d1 - d0)) : 0.0;
        if (log_interp_) {
            return std::exp((1.0 - w) * log_values_[i0] + w * log_values_[i1]);
        }
        return (1.0 - w) * values_[i0] + w * values_[i1];
    }

    size_t size() const { return depths_.size(); }
    double min_depth_km() const { return depths_.empty() ? 0.0 : depths_.front() * 1e-3; }
    double max_depth_km() const { return depths_.empty() ? 0.0 : depths_.back() * 1e-3; }

private:
    bool log_interp_ = false;
    std::vector<double> depths_;     /* [m], sorted ascending */
    std::vector<double> values_;
    std::vector<double> log_values_;
};

/* ---------- 2D Perple_X Thermodynamic Table Lookup ---------- */

class PerplexTable2D {
public:
    void load_from_file(const std::string &filename, bool bilinear, struct All_variables *E) {
        bilinear_ = bilinear;
        std::string text = read_and_broadcast_file(filename, E);
        std::istringstream in(text);
        std::string line;

        /* Line 1: |<perplex version>, Line 2: table filename */
        std::getline(in, line);
        std::getline(in, line);

        /* Line 3: dimension (must be 2) */
        int n_vars = 0;
        in >> n_vars;
        std::getline(in, line);
        if (n_vars != 2) {
            char msg[512];
            std::snprintf(msg, sizeof(msg),
                          "Perple_X file '%s' must be 2D (T(K), P(bar)), got dim=%d",
                          filename.c_str(), n_vars);
            myerror(E, msg);
        }

        /* Two axis definitions in either order */
        for (int a = 0; a < 2; ++a) {
            std::string var_name;
            in >> var_name;
            std::getline(in, line);
            if (var_name == "T(K)") {
                in >> min_T_; std::getline(in, line);
                in >> dT_;    std::getline(in, line);
                in >> nT_;    std::getline(in, line);
            } else if (var_name == "P(bar)") {
                in >> min_P_; std::getline(in, line);
                in >> dP_;    std::getline(in, line);
                in >> nP_;    std::getline(in, line);
                min_P_ *= 1.0e5; /* bar -> Pa */
                dP_    *= 1.0e5; /* bar -> Pa */
            } else {
                char msg[512];
                std::snprintf(msg, sizeof(msg),
                              "Perple_X file '%s': unexpected axis '%s' (expected T(K) or P(bar))",
                              filename.c_str(), var_name.c_str());
                myerror(E, msg);
            }
        }

        int n_cols = 0;
        in >> n_cols;
        std::getline(in, line);
        if (n_cols < 8 || nT_ <= 1 || nP_ <= 1 || dT_ <= 0.0 || dP_ <= 0.0) {
            char msg[512];
            std::snprintf(msg, sizeof(msg),
                          "Perple_X file '%s': invalid header (nT=%d, nP=%d, n_cols=%d)",
                          filename.c_str(), nT_, nP_, n_cols);
            myerror(E, msg);
        }

        /* Column headers */
        std::string col_line;
        std::getline(in, col_line);
        std::istringstream css(col_line);
        std::vector<std::string> col_names;
        std::string cname;
        while (css >> cname) col_names.push_back(cname);
        if (static_cast<int>(col_names.size()) < n_cols) {
            char msg[512];
            std::snprintf(msg, sizeof(msg),
                          "Perple_X file '%s': expected %d column headers, got %zu",
                          filename.c_str(), n_cols, col_names.size());
            myerror(E, msg);
        }

        bool T_varies_first = false;
        if (col_names[0] == "T(K)" && col_names[1] == "P(bar)") {
            T_varies_first = true;
        } else if (col_names[0] == "P(bar)" && col_names[1] == "T(K)") {
            T_varies_first = false;
        } else {
            char msg[512];
            std::snprintf(msg, sizeof(msg),
                          "Perple_X file '%s': first two columns must be T(K)/P(bar), got '%s', '%s'",
                          filename.c_str(), col_names[0].c_str(), col_names[1].c_str());
            myerror(E, msg);
        }

        int idx_rho = -1, idx_alpha = -1, idx_cp = -1, idx_vp = -1, idx_vs = -1, idx_h = -1;
        int idx_phase = -1;
        for (int c = 2; c < n_cols; ++c) {
            if (col_names[c] == "rho,kg/m3") idx_rho = c;
            else if (col_names[c] == "alpha,1/K") idx_alpha = c;
            else if (col_names[c] == "cp,J/K/kg") idx_cp = c;
            else if (col_names[c] == "vp,km/s") idx_vp = c;
            else if (col_names[c] == "vs,km/s") idx_vs = c;
            else if (col_names[c] == "h,J/kg") idx_h = c;
            else if (col_names[c] == "phase") idx_phase = c;
        }
        if (idx_rho < 0 || idx_alpha < 0 || idx_cp < 0) {
            char msg[512];
            std::snprintf(msg, sizeof(msg),
                          "Perple_X file '%s': missing required rho,kg/m3 / alpha,1/K / cp,J/K/kg columns",
                          filename.c_str());
            myerror(E, msg);
        }
        has_enthalpy_ = (idx_h >= 0);

        max_T_ = min_T_ + (nT_ - 1) * dT_;
        max_P_ = min_P_ + (nP_ - 1) * dP_;

        const size_t total = static_cast<size_t>(nT_) * static_cast<size_t>(nP_);
        rho_.assign(total, 3300.0);
        alpha_.assign(total, 3.0e-5);
        cp_.assign(total, 1200.0);
        enthalpy_.assign(total, 0.0);

        std::vector<double> prev_row(static_cast<size_t>(n_cols), 0.0);
        std::vector<double> row(static_cast<size_t>(n_cols), 0.0);
        size_t row_idx = 0;

        while (row_idx < total && std::getline(in, line)) {
            std::string trimmed = trim_copy(line);
            if (trimmed.empty()) continue;
            std::istringstream rls(trimmed);
            bool ok = true;
            for (int c = 0; c < n_cols; ++c) {
                std::string tok;
                if (!(rls >> tok)) {
                    ok = false;
                    break;
                }
                if (c == idx_phase) {
                    row[c] = 0.0;
                    continue;
                }
                char *endp = nullptr;
                double v = std::strtod(tok.c_str(), &endp);
                if (endp == tok.c_str() || !std::isfinite(v)) {
                    /* Match ASPECT NaN fallback: replace invalid token with previous valid row */
                    row[c] = prev_row[c];
                } else {
                    row[c] = v;
                }
            }
            if (!ok) continue;
            prev_row = row;

            const size_t iT = T_varies_first ? (row_idx % static_cast<size_t>(nT_))
                                             : (row_idx / static_cast<size_t>(nP_));
            const size_t iP = T_varies_first ? (row_idx / static_cast<size_t>(nT_))
                                             : (row_idx % static_cast<size_t>(nP_));
            const size_t k = iT * static_cast<size_t>(nP_) + iP;
            rho_[k]   = row[idx_rho];
            alpha_[k] = row[idx_alpha];
            cp_[k]    = row[idx_cp];
            if (idx_h >= 0) enthalpy_[k] = row[idx_h];
            ++row_idx;
        }

        if (row_idx < total) {
            char msg[512];
            std::snprintf(msg, sizeof(msg),
                          "Perple_X file '%s': expected %zu data rows (%d x %d), only parsed %zu",
                          filename.c_str(), total, nT_, nP_, row_idx);
            myerror(E, msg);
        }
    }

    double density(double T_K, double P_Pa) const { return lookup(rho_, T_K, P_Pa); }
    double thermal_expansivity(double T_K, double P_Pa, bool latent_heat) const {
        if (latent_heat && has_enthalpy_) {
            double r = lookup(rho_, T_K, P_Pa);
            double dhdp = dH_dP(T_K, P_Pa);
            double Tc = std::max(T_K, kMinTempK);
            double a = (1.0 - r * dhdp) / Tc;
            return std::clamp(a, 1.0e-7, 1.0e-3);
        }
        return lookup(alpha_, T_K, P_Pa);
    }
    double specific_heat(double T_K, double P_Pa, bool latent_heat) const {
        if (latent_heat && has_enthalpy_) {
            double c = dH_dT(T_K, P_Pa);
            return std::clamp(c, 200.0, 2.0e4);
        }
        return lookup(cp_, T_K, P_Pa);
    }

    double min_T() const { return min_T_; }
    double max_T() const { return max_T_; }
    double min_P_GPa() const { return min_P_ * 1e-9; }
    double max_P_GPa() const { return max_P_ * 1e-9; }
    int nT() const { return nT_; }
    int nP() const { return nP_; }

private:
    double lookup(const std::vector<double> &grid, double T_K, double P_Pa) const {
        double Tc = std::clamp(T_K, min_T_, max_T_);
        double Pc = std::clamp(P_Pa, min_P_, max_P_);
        double fT = (Tc - min_T_) / dT_;
        double fP = (Pc - min_P_) / dP_;
        int iT0 = std::clamp(static_cast<int>(std::floor(fT)), 0, nT_ - 2);
        int iP0 = std::clamp(static_cast<int>(std::floor(fP)), 0, nP_ - 2);
        double wT = std::clamp(fT - static_cast<double>(iT0), 0.0, 1.0);
        double wP = std::clamp(fP - static_cast<double>(iP0), 0.0, 1.0);

        if (!bilinear_) {
            int iT = (wT >= 0.5) ? (iT0 + 1) : iT0;
            int iP = (wP >= 0.5) ? (iP0 + 1) : iP0;
            return grid[static_cast<size_t>(iT) * static_cast<size_t>(nP_) + static_cast<size_t>(iP)];
        }
        const size_t stride = static_cast<size_t>(nP_);
        double v00 = grid[static_cast<size_t>(iT0) * stride + static_cast<size_t>(iP0)];
        double v01 = grid[static_cast<size_t>(iT0) * stride + static_cast<size_t>(iP0 + 1)];
        double v10 = grid[static_cast<size_t>(iT0 + 1) * stride + static_cast<size_t>(iP0)];
        double v11 = grid[static_cast<size_t>(iT0 + 1) * stride + static_cast<size_t>(iP0 + 1)];
        return (1.0 - wT) * ((1.0 - wP) * v00 + wP * v01) +
               wT * ((1.0 - wP) * v10 + wP * v11);
    }

    double dH_dT(double T_K, double P_Pa) const {
        double Tc = std::clamp(T_K, min_T_, max_T_);
        double T_lo = std::max(min_T_, Tc - 0.5 * dT_);
        double T_hi = std::min(max_T_, Tc + 0.5 * dT_);
        if (T_hi <= T_lo) return lookup(cp_, T_K, P_Pa);
        return (lookup(enthalpy_, T_hi, P_Pa) - lookup(enthalpy_, T_lo, P_Pa)) / (T_hi - T_lo);
    }

    double dH_dP(double T_K, double P_Pa) const {
        double Pc = std::clamp(P_Pa, min_P_, max_P_);
        double P_lo = std::max(min_P_, Pc - 0.5 * dP_);
        double P_hi = std::min(max_P_, Pc + 0.5 * dP_);
        if (P_hi <= P_lo) return 0.0;
        return (lookup(enthalpy_, T_K, P_hi) - lookup(enthalpy_, T_K, P_lo)) / (P_hi - P_lo);
    }

    bool bilinear_ = true;
    bool has_enthalpy_ = false;
    int nT_ = 0, nP_ = 0;
    double min_T_ = 0.0, max_T_ = 0.0, dT_ = 1.0;
    double min_P_ = 0.0, max_P_ = 0.0, dP_ = 1.0;
    std::vector<double> rho_;
    std::vector<double> alpha_;
    std::vector<double> cp_;
    std::vector<double> enthalpy_;
};

/* ---------- Compositional & Phase Averaging Helpers ---------- */

double average_composition_values(const std::vector<double> &fracs,
                                  const std::vector<double> &vals,
                                  ViscAvgScheme scheme) {
    const size_t n = fracs.size();
    if (n == 1) return vals[0];
    if (scheme == AVG_MAX_COMP) {
        size_t best = 0;
        for (size_t j = 1; j < n; ++j) {
            if (fracs[j] > fracs[best]) best = j;
        }
        return vals[best];
    }
    double sum_w = 0.0;
    for (double f : fracs) sum_w += f;
    if (sum_w <= 0.0) return vals[0];

    if (scheme == AVG_ARITHMETIC) {
        double acc = 0.0;
        for (size_t j = 0; j < n; ++j) acc += fracs[j] * vals[j];
        return acc / sum_w;
    }
    if (scheme == AVG_GEOMETRIC) {
        double acc = 0.0;
        for (size_t j = 0; j < n; ++j) {
            if (fracs[j] > 0.0) acc += fracs[j] * std::log(std::max(vals[j], 1e-300));
        }
        return std::exp(acc / sum_w);
    }
    /* Default: harmonic */
    double inv_acc = 0.0;
    for (size_t j = 0; j < n; ++j) {
        if (fracs[j] > 0.0) inv_acc += fracs[j] / std::max(vals[j], 1e-300);
    }
    return (inv_acc > 0.0) ? (sum_w / inv_acc) : vals[0];
}

/* Smooth phase averaging matching ASPECT PhaseFunction:
 *   Given n_phases = n_tr + 1 values v[0..n_tr] and phase transition functions X[0..n_tr-1] in [0,1],
 *   linear:      v_eff = v[0] + sum_{k=0}^{n_tr-1} X[k] * (v[k+1] - v[k])
 *   logarithmic: log(v_eff) = log(v[0]) + sum_{k=0}^{n_tr-1} X[k] * (log(v[k+1]) - log(v[k]))
 */
double phase_average_linear(const std::vector<double> &v, const std::vector<double> &X) {
    double out = v[0];
    for (size_t k = 0; k < X.size(); ++k) {
        out += X[k] * (v[k + 1] - v[k]);
    }
    return out;
}

double phase_average_log(const std::vector<double> &v, const std::vector<double> &X) {
    double out = std::log(std::max(v[0], 1e-300));
    for (size_t k = 0; k < X.size(); ++k) {
        out += X[k] * (std::log(std::max(v[k + 1], 1e-300)) - std::log(std::max(v[k], 1e-300)));
    }
    return std::exp(out);
}

/* ---------- 3D Drucker-Prager Yielding (ASPECT middle-circumscribing) ---------- */

double compute_dp_yield_stress(double pressure_Pa,
                               double cohesion_Pa,
                               double friction_rad,
                               double prefactor,
                               double max_yield_Pa) {
    const double sin_phi = std::sin(friction_rad);
    const double cos_phi = std::cos(friction_rad);
    const double stress_inv_part = 1.0 / (std::sqrt(3.0) * (3.0 + sin_phi));
    const double sy = ((6.0 * cohesion_Pa * cos_phi + 6.0 * pressure_Pa * sin_phi) * stress_inv_part) * prefactor;
    return std::min(std::max(sy, 0.0), max_yield_Pa);
}

double compute_dp_viscosity(double yield_stress_Pa,
                            double edot_ii_SI,
                            double non_yielding_visc_Pas,
                            bool use_damper,
                            double damper_visc_Pas) {
    double eta_y = yield_stress_Pa / (2.0 * edot_ii_SI);
    if (use_damper && damper_visc_Pas > 0.0) {
        eta_y = (damper_visc_Pas + eta_y) / (1.0 + damper_visc_Pas / std::max(non_yielding_visc_Pas, 1e-300));
    }
    return eta_y;
}

/* ---------- Peierls Creep (Approximate & Exact Newton-Raphson, ASPECT peierls_creep.cc) ---------- */

double compute_peierls_approx(double edot_ii, double P_Pa, double T_K,
                              double A, double n, double E_act, double V_act,
                              double sigma_p, double p_g, double q_g, double gamma) {
    const double H_RT = (E_act + P_Pa * V_act) / (kGasConstant * T_K);
    const double gp = std::pow(gamma, p_g);
    const double one_m_gp = std::max(1.0 - gp, 1e-12);
    const double s = H_RT * p_g * q_g * std::pow(one_m_gp, q_g - 1.0) * gp;
    const double sn = s + n;
    const double gsig = gamma * sigma_p;
    const double stress_term = 0.5 * gsig / std::pow(A * std::pow(gsig, n), 1.0 / sn);
    const double arg = std::min(H_RT * std::pow(one_m_gp, q_g) / sn, 340.0);
    const double arrh = std::exp(arg);
    const double sr_term = std::pow(edot_ii, 1.0 / sn - 1.0);
    double visc = stress_term * arrh * sr_term;
    if (!std::isfinite(visc) || visc > kMaxSingleMechVisc) visc = kMaxSingleMechVisc;
    return std::max(visc, 1e-30);
}

std::pair<double, double> peierls_log_edot_and_deriv(double log_stress, double P_Pa, double T_K,
                                                     double A, double n, double E_act, double V_act,
                                                     double sigma_p, double p_g, double q_g) {
    const double stress = std::exp(log_stress);
    const double ratio = std::min(stress / sigma_p, 1.0 - 1e-12);
    const double rp = std::pow(std::max(ratio, 1e-30), p_g);
    const double one_m_rp = std::max(1.0 - rp, 1e-12);
    const double H_RT = (E_act + P_Pa * V_act) / (kGasConstant * T_K);
    const double log_edot = std::log(A) + n * log_stress - H_RT * std::pow(one_m_rp, q_g);
    const double dlog_edot = n + H_RT * p_g * q_g * std::pow(one_m_rp, q_g - 1.0) * rp;
    return {log_edot, dlog_edot};
}

double compute_peierls_exact(double edot_ii, double P_Pa, double T_K,
                             double A, double n, double E_act, double V_act,
                             double sigma_p, double p_g, double q_g,
                             double gamma, double stress_cutoff) {
    const double log_edot_target = std::log(edot_ii);
    if (stress_cutoff > 0.0) {
        auto cut = peierls_log_edot_and_deriv(std::log(stress_cutoff), P_Pa, T_K,
                                              A, n, E_act, V_act, sigma_p, p_g, q_g);
        if (log_edot_target < cut.first) {
            return std::min(0.5 * stress_cutoff / edot_ii, kMaxSingleMechVisc);
        }
    }

    /* Initial guess from approximate Peierls viscosity */
    double visc0 = compute_peierls_approx(edot_ii, P_Pa, T_K,
                                          A, n, E_act, V_act, sigma_p, p_g, q_g, gamma);
    double stress0 = std::clamp(2.0 * visc0 * edot_ii, 1.0, 0.9999 * sigma_p);
    double log_s = std::log(stress0);
    const double log_s_max = std::log((1.0 - 1e-12) * sigma_p);

    for (int iter = 0; iter < 40; ++iter) {
        auto fd = peierls_log_edot_and_deriv(log_s, P_Pa, T_K,
                                             A, n, E_act, V_act, sigma_p, p_g, q_g);
        double res = fd.first - log_edot_target;
        if (std::fabs(res) < 1e-8) break;
        double deriv = std::max(fd.second, 1e-6);
        double step = std::clamp(res / deriv, -2.0, 2.0);
        log_s = std::clamp(log_s - step, -50.0, log_s_max);
    }

    double visc = 0.5 * std::exp(log_s) / edot_ii;
    if (!std::isfinite(visc) || visc > kMaxSingleMechVisc) visc = kMaxSingleMechVisc;
    return std::max(visc, 1e-30);
}

} // namespace

/* ---------- Full Material Model State Definition ---------- */

struct MaterialModelState {
    int model_type = MAT_MODEL_LEGACY;
    int eos_type = EOS_MODEL_LEGACY;

    /* Common physical scaling */
    double delta_T_override = 0.0;        /* <= 0 => use E->data.ref_temperature */
    double surface_T_K_override = -1.0;   /* < 0  => use E->control.surface_temp * Delta_T */
    double adiabatic_surface_T_K = 1600.0;
    double surface_pressure_Pa = 0.0;
    double adiabat_grad_for_visc = 0.0;   /* K/Pa, optional linear Boussinesq correction */
    int add_adiabat_for_visc = 0;         /* Add (T_adi(r)-T_adi(ro)) when Di==0 */

    double min_visc_Pas = 1.0e19;
    double max_visc_Pas = 1.0e24;
    ViscAvgScheme visc_avg_scheme = AVG_HARMONIC;

    int n_comps = 1;                      /* background + E->composition.ncomp */
    int n_phases = 1;                     /* 1 + number of phase transitions */

    /* Steinberger parameters */
    std::string sb_radial_file;
    std::string sb_lateral_file;
    int sb_use_lateral_avg_T = 1;
    double sb_max_lateral_var = 100.0;
    int sb_drucker_prager = 0;
    std::vector<double> sb_comp_prefactors;
    DepthTable1D sb_radial_table;
    DepthTable1D sb_lateral_table;

    /* Perple_X EOS parameters */
    std::vector<std::string> perplex_files;
    int perplex_bilinear = 1;
    int perplex_override_refstate = 1;
    int perplex_latent_heat = 0;
    std::vector<PerplexTable2D> perplex_tables;
    std::vector<double> perplex_ref_rho_local; /* [kg/m^3] on local radial nodes 1..lmesh.noz */

    /* Visco-Plastic parameters */
    VpFlowLaw vp_flow_law = VP_FLOW_COMPOSITE;
    VpYieldMechanism vp_yield_mech = VP_YIELD_DRUCKER;
    VpPeierlsMode vp_peierls_mode = VP_PEIERLS_OFF;

    double vp_min_strain_rate = 1.0e-20;
    double vp_ref_strain_rate = 1.0e-15;
    double vp_grain_size = 1.0e-3;
    int vp_plastic_damper = 0;
    double vp_plastic_damper_visc = 0.0;
    int vp_use_dyn_p_creep = 0;
    int vp_use_dyn_p_plastic = 0;
    int vp_allow_neg_p = 0;

    /* Phase transitions */
    std::vector<double> phase_depths_m;
    std::vector<double> phase_widths_m;
    std::vector<double> phase_temps_K;
    std::vector<double> phase_clapeyrons; /* Pa / K */

    /* Per-[comp][phase] creep & plasticity tables */
    std::vector<std::vector<double>> vp_min_visc;
    std::vector<std::vector<double>> vp_max_visc;
    std::vector<std::vector<double>> diff_A, diff_m, diff_E, diff_V;
    std::vector<std::vector<double>> disl_A, disl_n, disl_E, disl_V;
    std::vector<std::vector<double>> peierls_A, peierls_n, peierls_E, peierls_V;
    std::vector<std::vector<double>> peierls_stress, peierls_p, peierls_q, peierls_gamma, peierls_cutoff;
    std::vector<std::vector<double>> cohesion, friction_rad, max_yield, yield_prefactor;
    std::vector<double> limiter_expt;

    /* Frank-Kamenetskii parameters (per-comp) */
    std::vector<double> fk_prefactor, fk_ratio, fk_ref_T, fk_delta_T, fk_depth_scale;

    /* Strain weakening (per-comp) */
    int vp_strain_weakening = 0;
    double sw_start = 0.0;
    double sw_end = 1.0;
    double sw_cohesion_fac = 1.0;
    double sw_friction_fac = 1.0;
    double sw_visc_fac = 1.0;

    /* Diagnostics flag */
    bool printed_summary = false;
};

namespace {

inline double get_effective_delta_T(const struct All_variables *E) {
    if (E->mat_model && E->mat_model->delta_T_override > 0.0) {
        return E->mat_model->delta_T_override;
    }
    return static_cast<double>(E->data.ref_temperature);
}

inline double get_effective_surface_T_K(const struct All_variables *E) {
    if (E->mat_model && E->mat_model->surface_T_K_override >= 0.0) {
        return E->mat_model->surface_T_K_override;
    }
    return static_cast<double>(E->control.surface_temp) * get_effective_delta_T(E);
}

inline double compute_T_K_from_nd(const struct All_variables *E,
                                  double T_nd,
                                  double P_adi_Pa,
                                  double T_adi_K,
                                  double T_adi_surf_K) {
    const double dT = get_effective_delta_T(E);
    const double Ts = get_effective_surface_T_K(E);
    double T_K = Ts + T_nd * dT;
    if (E->mat_model) {
        if (E->mat_model->adiabat_grad_for_visc > 0.0) {
            T_K += E->mat_model->adiabat_grad_for_visc * P_adi_Pa;
        } else if (E->mat_model->add_adiabat_for_visc && E->control.disptn_number == 0.0f) {
            T_K += (T_adi_K - T_adi_surf_K);
        }
    }
    return std::max(T_K, kMinTempK);
}

inline void get_composition_fractions_at_gint(const struct All_variables *E,
                                              int m, int elem, int jj,
                                              int n_comps,
                                              std::vector<double> &fracs) {
    fracs.assign(static_cast<size_t>(n_comps), 0.0);
    if (n_comps <= 1 || !E->control.tracer || !E->composition.on || E->composition.ncomp <= 0) {
        fracs[0] = 1.0;
        return;
    }
    const int ends = enodes[E->mesh.nsd];
    const int n_fields = std::min(E->composition.ncomp, n_comps - 1);
    double sum_c = 0.0;
    for (int p = 0; p < n_fields; ++p) {
        double c_val = 0.0;
        for (int kk = 1; kk <= ends; ++kk) {
            double cn = E->composition.comp_node[m][p][E->ien[m][elem].node[kk]];
            cn = std::clamp(cn, 0.0, 1.0);
            c_val += cn * E->N.vpt[GNVINDEX(kk, jj)];
        }
        c_val = std::clamp(c_val, 0.0, 1.0);
        fracs[static_cast<size_t>(p + 1)] = c_val;
        sum_c += c_val;
    }
    if (sum_c > 1.0) {
        for (int p = 0; p < n_fields; ++p) fracs[static_cast<size_t>(p + 1)] /= sum_c;
        fracs[0] = 0.0;
    } else {
        fracs[0] = 1.0 - sum_c;
    }
}

inline void get_composition_fractions_at_node(const struct All_variables *E,
                                              int m, int node,
                                              int n_comps,
                                              std::vector<double> &fracs) {
    fracs.assign(static_cast<size_t>(n_comps), 0.0);
    if (n_comps <= 1 || !E->control.tracer || !E->composition.on || E->composition.ncomp <= 0) {
        fracs[0] = 1.0;
        return;
    }
    const int n_fields = std::min(E->composition.ncomp, n_comps - 1);
    double sum_c = 0.0;
    for (int p = 0; p < n_fields; ++p) {
        double cn = std::clamp(E->composition.comp_node[m][p][node], 0.0, 1.0);
        fracs[static_cast<size_t>(p + 1)] = cn;
        sum_c += cn;
    }
    if (sum_c > 1.0) {
        for (int p = 0; p < n_fields; ++p) fracs[static_cast<size_t>(p + 1)] /= sum_c;
        fracs[0] = 0.0;
    } else {
        fracs[0] = 1.0 - sum_c;
    }
}

inline void convert_mass_to_volume_fractions(const std::vector<double> &mass_fracs,
                                             const std::vector<double> &densities,
                                             std::vector<double> &vol_fracs) {
    const size_t n = mass_fracs.size();
    vol_fracs.resize(n);
    if (n == 1) {
        vol_fracs[0] = 1.0;
        return;
    }
    double sum_v = 0.0;
    for (size_t j = 0; j < n; ++j) {
        vol_fracs[j] = mass_fracs[j] / std::max(densities[j], 1.0);
        sum_v += vol_fracs[j];
    }
    if (sum_v > 0.0) {
        for (size_t j = 0; j < n; ++j) vol_fracs[j] /= sum_v;
    } else {
        vol_fracs.assign(n, 0.0);
        vol_fracs[0] = 1.0;
    }
}

void compute_horiz_avg_T_only(struct All_variables *E) {
    float *S1[NCS];
    for (int m = 1; m <= E->sphere.caps_per_proc; ++m) {
        S1[m] = static_cast<float *>(std::malloc(static_cast<size_t>(E->lmesh.nno + 1) * sizeof(float)));
        for (int i = 1; i <= E->lmesh.nno; ++i) {
            S1[m][i] = static_cast<float>(E->T[m][i]);
        }
    }
    return_horiz_ave_f(E, S1, E->Have.T);
    for (int m = 1; m <= E->sphere.caps_per_proc; ++m) {
        std::free(S1[m]);
    }
}

void print_material_scaling_summary(struct All_variables *E) {
    MaterialModelState *S = E->mat_model;
    if (!S || S->printed_summary || E->parallel.me != 0) return;
    S->printed_summary = true;

    const double R0 = static_cast<double>(E->data.radius_km) * 1.0e3;
    const double kappa0 = static_cast<double>(E->data.therm_diff);
    const double eta0 = static_cast<double>(E->data.ref_viscosity);
    const double dT = get_effective_delta_T(E);
    const double Ts = get_effective_surface_T_K(E);
    const double edot_scale = kappa0 / (R0 * R0);
    const double stress_scale = eta0 * edot_scale;
    const int gnoz = E->mesh.noz;

    const char *mname = (S->model_type == MAT_MODEL_STEINBERGER) ? "steinberger"
                      : (S->model_type == MAT_MODEL_VISCO_PLASTIC) ? "visco_plastic"
                      : "legacy";
    const char *ename = (S->eos_type == EOS_MODEL_PERPLEX) ? "perplex" : "legacy";

    fprintf(stderr,
            "\n=== CitcomS Material Model Scaling Summary ===\n"
            "  material_model = %s, eos_model = %s\n"
            "  R0 = %.3e m, refvisc = %.3e Pa*s, kappa0 = %.3e m^2/s\n"
            "  Delta_T = %.2f K (from Ra: %.2f K), T_surf = %.2f K\n"
            "  strain_rate_scale = %.3e s^-1, stress_scale = %.3e Pa\n"
            "  1D Adiabat: P_adi(surf->CMB) = %.3e -> %.3e Pa (%.2f GPa), "
            "T_adi(surf->CMB) = %.1f -> %.1f K\n",
            mname, ename, R0, eta0, kappa0, dT,
            static_cast<double>(E->data.ref_temperature), Ts,
            edot_scale, stress_scale,
            E->refstate.gP_adi[gnoz], E->refstate.gP_adi[1], E->refstate.gP_adi[1] * 1e-9,
            E->refstate.gT_adi[gnoz], E->refstate.gT_adi[1]);

    if (S->delta_T_override > 0.0 && E->data.ref_temperature > 0.0f) {
        double rel = std::fabs(S->delta_T_override - E->data.ref_temperature) / E->data.ref_temperature;
        if (rel > 0.01) {
            fprintf(stderr,
                    "  WARNING: material_deltaT (%.2f K) differs from Ra-derived ref_temperature (%.2f K) by %.1f%%.\n",
                    S->delta_T_override, static_cast<double>(E->data.ref_temperature), rel * 100.0);
        }
    }
    if (S->model_type == MAT_MODEL_STEINBERGER) {
        fprintf(stderr,
                "  Steinberger: radial='%s' (%zu pts, %.1f-%.1f km), lateral='%s' (%zu pts), "
                "use_lateral_avg_T=%d, max_lat_var=%g, drucker_prager=%d, visc=[%.2e, %.2e] Pa*s\n",
                S->sb_radial_file.c_str(), S->sb_radial_table.size(),
                S->sb_radial_table.min_depth_km(), S->sb_radial_table.max_depth_km(),
                S->sb_lateral_file.c_str(), S->sb_lateral_table.size(),
                S->sb_use_lateral_avg_T, S->sb_max_lateral_var, S->sb_drucker_prager,
                S->min_visc_Pas, S->max_visc_Pas);
    } else if (S->model_type == MAT_MODEL_VISCO_PLASTIC) {
        fprintf(stderr,
                "  Visco-Plastic: n_comps=%d, n_phases=%d, flow_law=%d, yield=%d, peierls=%d, "
                "edot_ref=%.2e s^-1, edot_min=%.2e s^-1, visc=[%.2e, %.2e] Pa*s\n",
                S->n_comps, S->n_phases, static_cast<int>(S->vp_flow_law),
                static_cast<int>(S->vp_yield_mech), static_cast<int>(S->vp_peierls_mode),
                S->vp_ref_strain_rate, S->vp_min_strain_rate, S->min_visc_Pas, S->max_visc_Pas);
    }
    if (S->eos_type == EOS_MODEL_PERPLEX) {
        fprintf(stderr,
                "  Perple_X EOS: %zu table(s), bilinear=%d, override_refstate=%d, latent_heat=%d\n",
                S->perplex_tables.size(), S->perplex_bilinear,
                S->perplex_override_refstate, S->perplex_latent_heat);
        for (size_t i = 0; i < S->perplex_tables.size(); ++i) {
            fprintf(stderr, "    table[%zu]: '%s' (%dx%d, T=[%.1f, %.1f] K, P=[%.2f, %.2f] GPa)\n",
                    i, S->perplex_files[i].c_str(),
                    S->perplex_tables[i].nT(), S->perplex_tables[i].nP(),
                    S->perplex_tables[i].min_T(), S->perplex_tables[i].max_T(),
                    S->perplex_tables[i].min_P_GPa(), S->perplex_tables[i].max_P_GPa());
        }
    }
    fprintf(stderr, "==============================================\n\n");
}

} // namespace

/* =========================================================================
 * Public API Implementation
 * ========================================================================= */

void material_model_input(struct All_variables *E) {
    const int m = E->parallel.me;

    if (E->mat_model == nullptr) {
        E->mat_model = new MaterialModelState();
    }
    MaterialModelState *S = E->mat_model;

    char buf[2048];
    input_string("material_model", buf, "legacy", m);
    std::string mstr = to_lower_copy(strip_quotes(buf));
    if (mstr == "legacy" || mstr == "system" || mstr.empty()) {
        S->model_type = MAT_MODEL_LEGACY;
    } else if (mstr == "steinberger") {
        S->model_type = MAT_MODEL_STEINBERGER;
    } else if (mstr == "visco_plastic" || mstr == "visco-plastic" || mstr == "viscoplastic") {
        S->model_type = MAT_MODEL_VISCO_PLASTIC;
    } else {
        char msg[512];
        std::snprintf(msg, sizeof(msg),
                      "Unknown material_model='%s' (expected legacy, steinberger, or visco_plastic)",
                      mstr.c_str());
        myerror(E, msg);
    }

    input_string("eos_model", buf, "legacy", m);
    std::string estr = to_lower_copy(strip_quotes(buf));
    if (estr == "legacy" || estr.empty()) {
        S->eos_type = EOS_MODEL_LEGACY;
    } else if (estr == "perplex" || estr == "perple_x") {
        S->eos_type = EOS_MODEL_PERPLEX;
    } else {
        char msg[512];
        std::snprintf(msg, sizeof(msg),
                      "Unknown eos_model='%s' (expected legacy or perplex)",
                      estr.c_str());
        myerror(E, msg);
    }

    /* Common physical scaling & solver controls (always read cleanly) */
    input_int("sdepv_iter_max", &(E->viscosity.sdepv_iter_max), "50,1,1000", m);
    input_double("material_deltaT", &(S->delta_T_override), "0.0", m);
    input_double("material_surface_T_K", &(S->surface_T_K_override), "-1.0", m);
    input_double("material_adiabatic_surface_T", &(S->adiabatic_surface_T_K), "1600.0", m);
    input_double("material_surface_pressure", &(S->surface_pressure_Pa), "0.0", m);
    input_double("material_adiabat_grad_for_visc", &(S->adiabat_grad_for_visc), "0.0", m);
    input_boolean("material_add_adiabat_for_visc", &(S->add_adiabat_for_visc), "off", m);
    input_double("material_min_visc", &(S->min_visc_Pas), "1.0e19", m);
    input_double("material_max_visc", &(S->max_visc_Pas), "1.0e24", m);

    input_string("material_visc_averaging", buf, "harmonic", m);
    std::string astr = to_lower_copy(strip_quotes(buf));
    if (astr == "harmonic") S->visc_avg_scheme = AVG_HARMONIC;
    else if (astr == "arithmetic") S->visc_avg_scheme = AVG_ARITHMETIC;
    else if (astr == "geometric") S->visc_avg_scheme = AVG_GEOMETRIC;
    else if (astr == "maximum_composition" || astr == "maximum composition" || astr == "max") S->visc_avg_scheme = AVG_MAX_COMP;
    else myerror(E, "Invalid material_visc_averaging (expected harmonic, arithmetic, geometric, or maximum_composition)");

    /* Number of compositions: background (0) + tracer compositions (1..ncomp) */
    if (E->control.tracer && E->composition.ncomp > 0) {
        S->n_comps = E->composition.ncomp + 1;
    } else {
        S->n_comps = 1;
    }

    /* Perple_X EOS parameters */
    if (S->eos_type == EOS_MODEL_PERPLEX) {
        input_string("eos_perplex_files", buf, "", m);
        std::string raw_files = strip_quotes(buf);
        S->perplex_files.clear();
        for (const auto &tok : split_delim(raw_files, ',')) {
            S->perplex_files.push_back(strip_quotes(tok));
        }
        if (S->perplex_files.empty()) {
            myerror(E, "eos_model=perplex requires non-empty eos_perplex_files");
        }
        if (static_cast<int>(S->perplex_files.size()) != 1 &&
            static_cast<int>(S->perplex_files.size()) != S->n_comps) {
            char msg[512];
            std::snprintf(msg, sizeof(msg),
                          "eos_perplex_files has %zu file(s), expected 1 or %d (background + %d tracer compositions)",
                          S->perplex_files.size(), S->n_comps, S->n_comps - 1);
            myerror(E, msg);
        }
        input_boolean("eos_perplex_bilinear", &(S->perplex_bilinear), "on", m);
        input_boolean("eos_perplex_override_refstate", &(S->perplex_override_refstate), "on", m);
        input_boolean("eos_perplex_latent_heat", &(S->perplex_latent_heat), "off", m);

        S->perplex_tables.resize(S->perplex_files.size());
        for (size_t i = 0; i < S->perplex_files.size(); ++i) {
            S->perplex_tables[i].load_from_file(S->perplex_files[i], S->perplex_bilinear != 0, E);
        }
    }

    /* Fast return if legacy viscosity model */
    if (S->model_type == MAT_MODEL_LEGACY) {
        return;
    }

    /* Shared strain rate & 3D Drucker-Prager plasticity parameters */
    input_double("vp_min_strain_rate", &(S->vp_min_strain_rate), "1.0e-20", m);
    input_double("vp_ref_strain_rate", &(S->vp_ref_strain_rate), "1.0e-15", m);
    if (S->vp_ref_strain_rate < S->vp_min_strain_rate) {
        myerror(E, "vp_ref_strain_rate must be >= vp_min_strain_rate");
    }
    input_boolean("vp_plastic_damper", &(S->vp_plastic_damper), "off", m);
    input_double("vp_plastic_damper_visc", &(S->vp_plastic_damper_visc), "0.0", m);
    input_boolean("vp_use_dynamic_pressure_creep", &(S->vp_use_dyn_p_creep), "off", m);
    input_boolean("vp_use_dynamic_pressure_plastic", &(S->vp_use_dyn_p_plastic), "off", m);
    input_boolean("vp_allow_neg_pressure", &(S->vp_allow_neg_p), "off", m);

    if (S->model_type == MAT_MODEL_STEINBERGER) {
        S->n_phases = 1;
        input_string("steinberger_radial_visc_file", buf,
                     "data/material_models/steinberger/radial-visc.txt", m);
        S->sb_radial_file = strip_quotes(buf);
        input_string("steinberger_lateral_visc_file", buf,
                     "data/material_models/steinberger/temp-viscosity-prefactor.txt", m);
        S->sb_lateral_file = strip_quotes(buf);

        input_boolean("steinberger_use_lateral_avg_T", &(S->sb_use_lateral_avg_T), "on", m);
        input_double("steinberger_max_lateral_var", &(S->sb_max_lateral_var), "100.0", m);
        if (S->sb_max_lateral_var < 1.0) S->sb_max_lateral_var = 1.0;
        input_boolean("steinberger_drucker_prager", &(S->sb_drucker_prager), "off", m);

        input_string("steinberger_comp_prefactors", buf, "1.0", m);
        auto cp_vals = parse_double_list(strip_quotes(buf));
        S->sb_comp_prefactors.assign(static_cast<size_t>(S->n_comps), 1.0);
        if (cp_vals.size() == 1) {
            S->sb_comp_prefactors.assign(static_cast<size_t>(S->n_comps), cp_vals[0]);
        } else if (!cp_vals.empty()) {
            if (static_cast<int>(cp_vals.size()) < S->n_comps) {
                myerror(E, "steinberger_comp_prefactors must have 1 or (1 + ncomp) entries");
            }
            for (int c = 0; c < S->n_comps; ++c) S->sb_comp_prefactors[c] = cp_vals[c];
        }

        /* Load lookup tables: log-linear for radial viscosity, linear for H/(nR) */
        S->sb_radial_table.load_from_file(S->sb_radial_file, true, E);
        S->sb_lateral_table.load_from_file(S->sb_lateral_file, false, E);

        if (S->sb_drucker_prager) {
            input_string("vp_cohesion", buf, "1.0e20", m);
            S->cohesion = parse_comp_phase_table(strip_quotes(buf), S->n_comps, 1, 1.0e20, "vp_cohesion", E);
            input_string("vp_friction_angle", buf, "0.0", m);
            S->friction_rad = parse_comp_phase_table(strip_quotes(buf), S->n_comps, 1, 0.0, "vp_friction_angle", E);
            for (auto &row : S->friction_rad) for (double &v : row) v *= kDegToRad;
            input_string("vp_max_yield_stress", buf, "1.0e12", m);
            S->max_yield = parse_comp_phase_table(strip_quotes(buf), S->n_comps, 1, 1.0e12, "vp_max_yield_stress", E);
            input_string("vp_yield_prefactor", buf, "1.0", m);
            S->yield_prefactor = parse_comp_phase_table(strip_quotes(buf), S->n_comps, 1, 1.0, "vp_yield_prefactor", E);
        }
        return;
    }

    /* MAT_MODEL_VISCO_PLASTIC */
    input_string("vp_flow_law", buf, "composite", m);
    std::string fl = to_lower_copy(strip_quotes(buf));
    if (fl == "composite") S->vp_flow_law = VP_FLOW_COMPOSITE;
    else if (fl == "diffusion") S->vp_flow_law = VP_FLOW_DIFFUSION;
    else if (fl == "dislocation") S->vp_flow_law = VP_FLOW_DISLOCATION;
    else if (fl == "minimum" || fl == "minimum_diffusion_dislocation") S->vp_flow_law = VP_FLOW_MINIMUM;
    else if (fl == "frank_kamenetskii" || fl == "frank kamenetskii" || fl == "fk") S->vp_flow_law = VP_FLOW_FRANK_KAMENETSKII;
    else myerror(E, "Invalid vp_flow_law (expected composite, diffusion, dislocation, minimum, or frank_kamenetskii)");

    input_string("vp_yield_mechanism", buf, "drucker", m);
    std::string ym = to_lower_copy(strip_quotes(buf));
    if (ym == "drucker" || ym == "drucker_prager") S->vp_yield_mech = VP_YIELD_DRUCKER;
    else if (ym == "limiter" || ym == "stress_limiter") S->vp_yield_mech = VP_YIELD_LIMITER;
    else if (ym == "none" || ym == "off") S->vp_yield_mech = VP_YIELD_NONE;
    else myerror(E, "Invalid vp_yield_mechanism (expected drucker, limiter, or none)");

    input_string("vp_peierls", buf, "off", m);
    std::string pm = to_lower_copy(strip_quotes(buf));
    if (pm == "off" || pm == "none" || pm == "0" || pm == "false") S->vp_peierls_mode = VP_PEIERLS_OFF;
    else if (pm == "approximate" || pm == "approx" || pm == "on" || pm == "1") S->vp_peierls_mode = VP_PEIERLS_APPROX;
    else if (pm == "exact") S->vp_peierls_mode = VP_PEIERLS_EXACT;
    else myerror(E, "Invalid vp_peierls (expected off, approximate, or exact)");

    input_double("vp_grain_size", &(S->vp_grain_size), "1.0e-3", m);

    /* Phase transitions */
    input_string("vp_phase_depths", buf, "", m);
    S->phase_depths_m = parse_double_list(strip_quotes(buf));
    const int n_tr = static_cast<int>(S->phase_depths_m.size());
    S->n_phases = n_tr + 1;

    if (n_tr > 0) {
        input_string("vp_phase_widths", buf, "", m);
        S->phase_widths_m = parse_double_list(strip_quotes(buf));
        if (S->phase_widths_m.empty()) S->phase_widths_m.assign(static_cast<size_t>(n_tr), 20.0e3);
        else if (S->phase_widths_m.size() == 1) S->phase_widths_m.assign(static_cast<size_t>(n_tr), S->phase_widths_m[0]);
        else if (static_cast<int>(S->phase_widths_m.size()) != n_tr)
            myerror(E, "vp_phase_widths length must match vp_phase_depths");

        input_string("vp_phase_temps", buf, "", m);
        S->phase_temps_K = parse_double_list(strip_quotes(buf));
        if (S->phase_temps_K.empty()) S->phase_temps_K.assign(static_cast<size_t>(n_tr), 1600.0);
        else if (S->phase_temps_K.size() == 1) S->phase_temps_K.assign(static_cast<size_t>(n_tr), S->phase_temps_K[0]);
        else if (static_cast<int>(S->phase_temps_K.size()) != n_tr)
            myerror(E, "vp_phase_temps length must match vp_phase_depths");

        input_string("vp_phase_clapeyrons", buf, "", m);
        S->phase_clapeyrons = parse_double_list(strip_quotes(buf));
        if (S->phase_clapeyrons.empty()) S->phase_clapeyrons.assign(static_cast<size_t>(n_tr), 0.0);
        else if (S->phase_clapeyrons.size() == 1) S->phase_clapeyrons.assign(static_cast<size_t>(n_tr), S->phase_clapeyrons[0]);
        else if (static_cast<int>(S->phase_clapeyrons.size()) != n_tr)
            myerror(E, "vp_phase_clapeyrons length must match vp_phase_depths");
    }

    /* Per-composition/phase min & max viscosity */
    input_string("vp_min_visc", buf, "", m);
    S->vp_min_visc = parse_comp_phase_table(strip_quotes(buf), S->n_comps, S->n_phases, S->min_visc_Pas, "vp_min_visc", E);
    input_string("vp_max_visc", buf, "", m);
    S->vp_max_visc = parse_comp_phase_table(strip_quotes(buf), S->n_comps, S->n_phases, S->max_visc_Pas, "vp_max_visc", E);

    /* Diffusion creep */
    input_string("vp_diff_A", buf, "1.5e-15", m);
    S->diff_A = parse_comp_phase_table(strip_quotes(buf), S->n_comps, S->n_phases, 1.5e-15, "vp_diff_A", E);
    input_string("vp_diff_m", buf, "3.0", m);
    S->diff_m = parse_comp_phase_table(strip_quotes(buf), S->n_comps, S->n_phases, 3.0, "vp_diff_m", E);
    input_string("vp_diff_E", buf, "375.0e3", m);
    S->diff_E = parse_comp_phase_table(strip_quotes(buf), S->n_comps, S->n_phases, 375.0e3, "vp_diff_E", E);
    input_string("vp_diff_V", buf, "6.0e-6", m);
    S->diff_V = parse_comp_phase_table(strip_quotes(buf), S->n_comps, S->n_phases, 6.0e-6, "vp_diff_V", E);

    /* Dislocation creep */
    input_string("vp_disl_A", buf, "1.1e-16", m);
    S->disl_A = parse_comp_phase_table(strip_quotes(buf), S->n_comps, S->n_phases, 1.1e-16, "vp_disl_A", E);
    input_string("vp_disl_n", buf, "3.5", m);
    S->disl_n = parse_comp_phase_table(strip_quotes(buf), S->n_comps, S->n_phases, 3.5, "vp_disl_n", E);
    input_string("vp_disl_E", buf, "530.0e3", m);
    S->disl_E = parse_comp_phase_table(strip_quotes(buf), S->n_comps, S->n_phases, 530.0e3, "vp_disl_E", E);
    input_string("vp_disl_V", buf, "1.4e-5", m);
    S->disl_V = parse_comp_phase_table(strip_quotes(buf), S->n_comps, S->n_phases, 1.4e-5, "vp_disl_V", E);

    /* Frank-Kamenetskii */
    if (S->vp_flow_law == VP_FLOW_FRANK_KAMENETSKII) {
        auto read_comp_vec = [&](const char *key, const char *def, double fb) {
            input_string(key, buf, def, m);
            auto t = parse_comp_phase_table(strip_quotes(buf), S->n_comps, 1, fb, key, E);
            std::vector<double> out(static_cast<size_t>(S->n_comps), fb);
            for (int c = 0; c < S->n_comps; ++c) out[c] = t[c][0];
            return out;
        };
        S->fk_prefactor   = read_comp_vec("vp_fk_prefactor", "1.0e21", 1.0e21);
        S->fk_ratio       = read_comp_vec("vp_fk_ratio", "1.0e4", 1.0e4);
        S->fk_ref_T       = read_comp_vec("vp_fk_ref_T", "1600.0", 1600.0);
        S->fk_delta_T     = read_comp_vec("vp_fk_delta_T", "1300.0", 1300.0);
        S->fk_depth_scale = read_comp_vec("vp_fk_depth_scale", "0.0", 0.0);
    }

    /* Peierls creep */
    if (S->vp_peierls_mode != VP_PEIERLS_OFF) {
        input_string("vp_peierls_A", buf, "1.4e-19", m);
        S->peierls_A = parse_comp_phase_table(strip_quotes(buf), S->n_comps, S->n_phases, 1.4e-19, "vp_peierls_A", E);
        input_string("vp_peierls_n", buf, "2.0", m);
        S->peierls_n = parse_comp_phase_table(strip_quotes(buf), S->n_comps, S->n_phases, 2.0, "vp_peierls_n", E);
        input_string("vp_peierls_E", buf, "320.0e3", m);
        S->peierls_E = parse_comp_phase_table(strip_quotes(buf), S->n_comps, S->n_phases, 320.0e3, "vp_peierls_E", E);
        input_string("vp_peierls_V", buf, "0.0", m);
        S->peierls_V = parse_comp_phase_table(strip_quotes(buf), S->n_comps, S->n_phases, 0.0, "vp_peierls_V", E);
        input_string("vp_peierls_stress", buf, "8.5e9", m);
        S->peierls_stress = parse_comp_phase_table(strip_quotes(buf), S->n_comps, S->n_phases, 8.5e9, "vp_peierls_stress", E);
        input_string("vp_peierls_p", buf, "0.5", m);
        S->peierls_p = parse_comp_phase_table(strip_quotes(buf), S->n_comps, S->n_phases, 0.5, "vp_peierls_p", E);
        input_string("vp_peierls_q", buf, "1.0", m);
        S->peierls_q = parse_comp_phase_table(strip_quotes(buf), S->n_comps, S->n_phases, 1.0, "vp_peierls_q", E);
        input_string("vp_peierls_gamma", buf, "0.17", m);
        S->peierls_gamma = parse_comp_phase_table(strip_quotes(buf), S->n_comps, S->n_phases, 0.17, "vp_peierls_gamma", E);
        input_string("vp_peierls_cutoff", buf, "0.0", m);
        S->peierls_cutoff = parse_comp_phase_table(strip_quotes(buf), S->n_comps, S->n_phases, 0.0, "vp_peierls_cutoff", E);
    }

    /* Plasticity / stress limiter */
    input_string("vp_cohesion", buf, "1.0e20", m);
    S->cohesion = parse_comp_phase_table(strip_quotes(buf), S->n_comps, S->n_phases, 1.0e20, "vp_cohesion", E);
    input_string("vp_friction_angle", buf, "0.0", m);
    S->friction_rad = parse_comp_phase_table(strip_quotes(buf), S->n_comps, S->n_phases, 0.0, "vp_friction_angle", E);
    for (auto &row : S->friction_rad) for (double &v : row) v *= kDegToRad;
    input_string("vp_max_yield_stress", buf, "1.0e12", m);
    S->max_yield = parse_comp_phase_table(strip_quotes(buf), S->n_comps, S->n_phases, 1.0e12, "vp_max_yield_stress", E);
    input_string("vp_yield_prefactor", buf, "1.0", m);
    S->yield_prefactor = parse_comp_phase_table(strip_quotes(buf), S->n_comps, S->n_phases, 1.0, "vp_yield_prefactor", E);

    input_string("vp_limiter_expt", buf, "10.0", m);
    auto lim_t = parse_comp_phase_table(strip_quotes(buf), S->n_comps, 1, 10.0, "vp_limiter_expt", E);
    S->limiter_expt.resize(static_cast<size_t>(S->n_comps));
    for (int c = 0; c < S->n_comps; ++c) S->limiter_expt[c] = std::max(lim_t[c][0], 1.0);

    /* Optional strain weakening */
    input_boolean("vp_strain_weakening", &(S->vp_strain_weakening), "off", m);
    if (S->vp_strain_weakening) {
        input_double("vp_sw_start", &(S->sw_start), "0.0", m);
        input_double("vp_sw_end", &(S->sw_end), "1.0", m);
        input_double("vp_sw_cohesion_factor", &(S->sw_cohesion_fac), "1.0", m);
        input_double("vp_sw_friction_factor", &(S->sw_friction_fac), "1.0", m);
        input_double("vp_sw_visc_factor", &(S->sw_visc_fac), "1.0", m);
    }
}

void material_model_free(struct All_variables *E) {
    if (E && E->mat_model) {
        delete E->mat_model;
        E->mat_model = nullptr;
    }
}

int material_model_is_active(const struct All_variables *E) {
    return (E && E->mat_model && E->mat_model->model_type != MAT_MODEL_LEGACY) ? 1 : 0;
}

int material_model_eos_is_perplex(const struct All_variables *E) {
    return (E && E->mat_model && E->mat_model->eos_type == EOS_MODEL_PERPLEX) ? 1 : 0;
}

int material_model_is_nonlinear(const struct All_variables *E) {
    if (!E || !E->mat_model) return 0;
    const MaterialModelState *S = E->mat_model;
    if (S->model_type == MAT_MODEL_STEINBERGER) {
        return (S->sb_drucker_prager != 0) ? 1 : 0;
    }
    if (S->model_type == MAT_MODEL_VISCO_PLASTIC) {
        if (S->vp_flow_law == VP_FLOW_DISLOCATION ||
            S->vp_flow_law == VP_FLOW_COMPOSITE ||
            S->vp_flow_law == VP_FLOW_MINIMUM) {
            return 1;
        }
        if (S->vp_peierls_mode != VP_PEIERLS_OFF) return 1;
        if (S->vp_yield_mech != VP_YIELD_NONE) {
            /* Check if cohesion < 1e18 Pa so plasticity could actually trigger */
            for (const auto &row : S->cohesion) {
                for (double c : row) {
                    if (c < 1.0e18) return 1;
                }
            }
            if (S->vp_yield_mech == VP_YIELD_LIMITER) return 1;
        }
        if (S->vp_use_dyn_p_creep || S->vp_use_dyn_p_plastic) return 1;
    }
    return 0;
}

/* =========================================================================
 * Phase 1 & Phase 4: 1D Adiabatic / Hydrostatic Reference State
 * ========================================================================= */

void material_model_compute_refstate(struct All_variables *E) {
    const int gnoz = E->mesh.noz;
    const int noz = E->lmesh.noz;
    const int nzs = E->lmesh.nzs;
    const double R0 = static_cast<double>(E->data.radius_km) * 1.0e3;
    const double rho0 = static_cast<double>(E->data.density);
    const double g0 = static_cast<double>(E->data.grav_acc);
    const double alpha0 = static_cast<double>(E->data.therm_exp);
    const double cp0 = static_cast<double>(E->data.Cp);

    const double P_surf = (E->mat_model) ? E->mat_model->surface_pressure_Pa : 0.0;
    const double T_adi_surf = (E->mat_model) ? E->mat_model->adiabatic_surface_T_K : 1600.0;

    /* Gather global 1D refstate profiles across vertical_comm (handles shared boundary nodes cleanly) */
    std::vector<double> loc_rho(static_cast<size_t>(gnoz + 1), 0.0);
    std::vector<double> loc_grav(static_cast<size_t>(gnoz + 1), 0.0);
    std::vector<double> loc_alpha(static_cast<size_t>(gnoz + 1), 0.0);
    std::vector<double> loc_cp(static_cast<size_t>(gnoz + 1), 0.0);
    std::vector<double> loc_cnt(static_cast<size_t>(gnoz + 1), 0.0);

    for (int i = 1; i <= noz; ++i) {
        int gz = nzs + i - 1;
        loc_rho[gz]   = E->refstate.rho[i];
        loc_grav[gz]  = E->refstate.gravity[i];
        loc_alpha[gz] = E->refstate.thermal_expansivity[i];
        loc_cp[gz]    = E->refstate.heat_capacity[i];
        loc_cnt[gz]   = 1.0;
    }

    std::vector<double> grho(static_cast<size_t>(gnoz + 1), 1.0);
    std::vector<double> ggrav(static_cast<size_t>(gnoz + 1), 1.0);
    std::vector<double> galpha(static_cast<size_t>(gnoz + 1), 1.0);
    std::vector<double> gcp(static_cast<size_t>(gnoz + 1), 1.0);
    std::vector<double> gcnt(static_cast<size_t>(gnoz + 1), 1.0);

    if (E->parallel.nprocz > 1) {
        MPI_Allreduce(loc_rho.data(), grho.data(), gnoz + 1, MPI_DOUBLE, MPI_SUM, E->parallel.vertical_comm);
        MPI_Allreduce(loc_grav.data(), ggrav.data(), gnoz + 1, MPI_DOUBLE, MPI_SUM, E->parallel.vertical_comm);
        MPI_Allreduce(loc_alpha.data(), galpha.data(), gnoz + 1, MPI_DOUBLE, MPI_SUM, E->parallel.vertical_comm);
        MPI_Allreduce(loc_cp.data(), gcp.data(), gnoz + 1, MPI_DOUBLE, MPI_SUM, E->parallel.vertical_comm);
        MPI_Allreduce(loc_cnt.data(), gcnt.data(), gnoz + 1, MPI_DOUBLE, MPI_SUM, E->parallel.vertical_comm);
        for (int gz = 1; gz <= gnoz; ++gz) {
            if (gcnt[gz] > 0.0) {
                grho[gz] /= gcnt[gz];
                ggrav[gz] /= gcnt[gz];
                galpha[gz] /= gcnt[gz];
                gcp[gz] /= gcnt[gz];
            }
        }
    } else {
        grho = loc_rho;
        ggrav = loc_grav;
        galpha = loc_alpha;
        gcp = loc_cp;
    }

    const double *r = E->sphere.gr;
    double *gP = E->refstate.gP_adi;
    double *gT = E->refstate.gT_adi;

    if (material_model_eos_is_perplex(E)) {
        /* Self-consistent 1D Perple_X adiabat integration from surface (gz = gnoz) to CMB (gz = 1) */
        MaterialModelState *S = E->mat_model;
        const PerplexTable2D &bg = S->perplex_tables[0];
        const bool lh = (S->perplex_latent_heat != 0);

        std::vector<double> rho_si(static_cast<size_t>(gnoz + 1), rho0);
        std::vector<double> alpha_si(static_cast<size_t>(gnoz + 1), alpha0);
        std::vector<double> cp_si(static_cast<size_t>(gnoz + 1), cp0);

        gP[gnoz] = P_surf;
        gT[gnoz] = T_adi_surf;
        rho_si[gnoz]   = bg.density(gT[gnoz], gP[gnoz]);
        alpha_si[gnoz] = bg.thermal_expansivity(gT[gnoz], gP[gnoz], lh);
        cp_si[gnoz]    = bg.specific_heat(gT[gnoz], gP[gnoz], lh);

        for (int gz = gnoz - 1; gz >= 1; --gz) {
            const double dz = (r[gz + 1] - r[gz]) * R0;
            const double g_top = ggrav[gz + 1] * g0;
            const double g_bot = ggrav[gz] * g0;

            /* Predictor from gz+1 */
            double P_cur = gP[gz + 1] + rho_si[gz + 1] * g_top * dz;
            double T_cur = gT[gz + 1] * std::exp(alpha_si[gz + 1] * g_top * dz / std::max(cp_si[gz + 1], 100.0));

            /* Trapezoidal fixed-point corrector (4 iterations converges to < 1e-10) */
            for (int it = 0; it < 5; ++it) {
                double r_b = bg.density(T_cur, P_cur);
                double a_b = bg.thermal_expansivity(T_cur, P_cur, lh);
                double c_b = std::max(bg.specific_heat(T_cur, P_cur, lh), 100.0);
                P_cur = gP[gz + 1] + 0.5 * (rho_si[gz + 1] * g_top + r_b * g_bot) * dz;
                double dlnT = 0.5 * (alpha_si[gz + 1] * g_top / std::max(cp_si[gz + 1], 100.0) +
                                     a_b * g_bot / c_b) * dz;
                T_cur = gT[gz + 1] * std::exp(dlnT);
                rho_si[gz] = r_b;
                alpha_si[gz] = a_b;
                cp_si[gz] = c_b;
            }
            gP[gz] = P_cur;
            gT[gz] = T_cur;
        }

        S->perplex_ref_rho_local.resize(static_cast<size_t>(noz + 1), rho0);
        for (int i = 1; i <= noz; ++i) {
            int gz = nzs + i - 1;
            S->perplex_ref_rho_local[i] = rho_si[gz];
            if (S->perplex_override_refstate) {
                E->refstate.rho[i]                 = rho_si[gz] / rho0;
                E->refstate.thermal_expansivity[i] = alpha_si[gz] / alpha0;
                E->refstate.heat_capacity[i]       = cp_si[gz] / cp0;
            }
        }
    } else {
        /* Standard 1D hydrostatic & adiabatic integration from CitcomS refstate */
        gP[gnoz] = P_surf;
        gT[gnoz] = T_adi_surf;
        const double p_scale = rho0 * g0 * R0;
        const double adi_scale = (alpha0 * g0 * R0) / std::max(cp0, 100.0);

        for (int gz = gnoz - 1; gz >= 1; --gz) {
            const double dr = r[gz + 1] - r[gz];
            gP[gz] = gP[gz + 1] + 0.5 * (grho[gz] * ggrav[gz] + grho[gz + 1] * ggrav[gz + 1]) * p_scale * dr;
            double term0 = (galpha[gz] * ggrav[gz]) / std::max(gcp[gz], 1e-6);
            double term1 = (galpha[gz + 1] * ggrav[gz + 1]) / std::max(gcp[gz + 1], 1e-6);
            gT[gz] = gT[gz + 1] * std::exp(0.5 * (term0 + term1) * adi_scale * dr);
        }
    }

    for (int i = 1; i <= noz; ++i) {
        int gz = nzs + i - 1;
        E->refstate.P_adi[i] = gP[gz];
        E->refstate.T_adi[i] = gT[gz];
    }

    if (material_model_is_active(E) || material_model_eos_is_perplex(E)) {
        print_material_scaling_summary(E);
    }
}

/* =========================================================================
 * Phase 2 & Phase 3: Viscosity Evaluation (Steinberger & Visco-Plastic)
 * ========================================================================= */

void material_model_compute_viscosity(struct All_variables *E, float **evisc) {
    MaterialModelState *S = E->mat_model;
    if (!S || S->model_type == MAT_MODEL_LEGACY) return;

    const int caps = E->sphere.caps_per_proc;
    const int nel = E->lmesh.nel;
    const int noz = E->lmesh.noz;
    const int vpts = vpoints[E->mesh.nsd];
    const int ends = enodes[E->mesh.nsd];

    const double R0 = static_cast<double>(E->data.radius_km) * 1.0e3;
    const double ro = static_cast<double>(E->sphere.ro);
    const double kappa0 = static_cast<double>(E->data.therm_diff);
    const double eta0 = static_cast<double>(E->data.ref_viscosity);
    const double edot_scale = kappa0 / (R0 * R0);
    const double stress_scale = eta0 * edot_scale;
    const double T_adi_surf = E->refstate.gT_adi[E->mesh.noz];

    const bool use_ref_edot = (!E->control.restart) &&
                              (E->monitor.solution_cycles == 0) &&
                              (E->monitor.visc_iter_count == 0);

    const bool need_edot = (material_model_is_nonlinear(E) != 0);
    std::vector<float> eedot(static_cast<size_t>(nel + 2), 0.0f);

    /* For Steinberger with lateral-average temperature: refresh E->Have.T right now */
    if (S->model_type == MAT_MODEL_STEINBERGER && S->sb_use_lateral_avg_T) {
        compute_horiz_avg_T_only(E);
    }

    /* Optional projection buffers for CitcomS yield diagnostics (E->VIY, E->SIGY) */
    const bool write_yield_diag =
        (E->VIY[E->mesh.levmax][1] != nullptr && E->SIGY[E->mesh.levmax][1] != nullptr) &&
        ((S->model_type == MAT_MODEL_VISCO_PLASTIC && S->vp_yield_mech != VP_YIELD_NONE) ||
         (S->model_type == MAT_MODEL_STEINBERGER && S->sb_drucker_prager != 0));
    float *eetty[NCS] = {nullptr};
    float *esigY[NCS] = {nullptr};
    if (write_yield_diag) {
        for (int m = 1; m <= caps; ++m) {
            eetty[m] = static_cast<float *>(std::calloc(static_cast<size_t>(nel + 2), sizeof(float)));
            esigY[m] = static_cast<float *>(std::calloc(static_cast<size_t>(nel + 2), sizeof(float)));
        }
    }

    std::vector<double> mass_fracs(static_cast<size_t>(S->n_comps), 0.0);
    std::vector<double> vol_fracs(static_cast<size_t>(S->n_comps), 0.0);
    std::vector<double> comp_dens(static_cast<size_t>(S->n_comps), 3300.0);
    std::vector<double> comp_viscs(static_cast<size_t>(S->n_comps), eta0);
    std::vector<double> X_phase(S->phase_depths_m.size(), 0.0);

    for (int m = 1; m <= caps; ++m) {
        if (need_edot && !use_ref_edot) {
            strain_rate_2_inv(E, m, eedot.data(), 1);
        }

        for (int e = 1; e <= nel; ++e) {
            double TT[9], rr[9], PP_adi[9], TT_adi[9], TT_have[9], RHO_g[9];
            for (int kk = 1; kk <= ends; ++kk) {
                const int node = E->ien[m][e].node[kk];
                const int nz = ((node - 1) % noz) + 1;
                TT[kk] = E->T[m][node];
                rr[kk] = E->sx[m][3][node];
                PP_adi[kk] = E->refstate.P_adi[nz];
                TT_adi[kk] = E->refstate.T_adi[nz];
                TT_have[kk] = (S->model_type == MAT_MODEL_STEINBERGER && S->sb_use_lateral_avg_T)
                              ? static_cast<double>(E->Have.T[nz]) : 0.0;
                RHO_g[kk] = E->refstate.rho[nz] * static_cast<double>(E->data.density) *
                            E->refstate.gravity[nz] * static_cast<double>(E->data.grav_acc);
            }

            /* CRITICAL 0.5 FACTOR: CitcomS strain_rate_2_inv(..., 1) returns 2 * edot_II^* */
            double edot_ii = S->vp_ref_strain_rate;
            if (need_edot && !use_ref_edot) {
                edot_ii = std::max(0.5 * static_cast<double>(eedot[e]) * edot_scale, S->vp_min_strain_rate);
            }
            const double P_dyn_Pa = (E->P[m] != nullptr) ? (E->P[m][e] * stress_scale) : 0.0;

            double sum_y_ratio = 0.0;
            double last_sigY_nd = 0.0;

            for (int jj = 1; jj <= vpts; ++jj) {
                double T_nd = 0.0, r_gp = 0.0, P_adi = 0.0, T_adi = 0.0, T_have_nd = 0.0, rhog = 0.0;
                for (int kk = 1; kk <= ends; ++kk) {
                    const double Nv = E->N.vpt[GNVINDEX(kk, jj)];
                    T_nd += TT[kk] * Nv;
                    r_gp += rr[kk] * Nv;
                    P_adi += PP_adi[kk] * Nv;
                    T_adi += TT_adi[kk] * Nv;
                    T_have_nd += TT_have[kk] * Nv;
                    rhog += RHO_g[kk] * Nv;
                }

                const double depth_m = std::max((ro - r_gp) * R0, 0.0);
                const double T_K = compute_T_K_from_nd(E, T_nd, P_adi, T_adi, T_adi_surf);

                get_composition_fractions_at_gint(E, m, e, jj, S->n_comps, mass_fracs);

                /* If Perple_X EOS has multiple tables, convert mass fractions -> volume fractions (ASPECT steinberger.cc:302) */
                if (S->eos_type == EOS_MODEL_PERPLEX &&
                    static_cast<int>(S->perplex_tables.size()) == S->n_comps &&
                    S->n_comps > 1) {
                    for (int c = 0; c < S->n_comps; ++c) {
                        comp_dens[c] = S->perplex_tables[c].density(T_K, P_adi);
                    }
                    convert_mass_to_volume_fractions(mass_fracs, comp_dens, vol_fracs);
                } else {
                    vol_fracs = mass_fracs;
                }

                double eta_SI = eta0;

                if (S->model_type == MAT_MODEL_STEINBERGER) {
                    double dT_lat = 0.0;
                    if (S->sb_use_lateral_avg_T) {
                        double T_have_K = compute_T_K_from_nd(E, T_have_nd, P_adi, T_adi, T_adi_surf);
                        dT_lat = T_K - T_have_K;
                    } else {
                        dT_lat = T_K - T_adi;
                    }

                    const double H_nR = S->sb_lateral_table.evaluate(depth_m);
                    const double log_tf = -H_nR * dT_lat / (T_K * std::max(T_adi, kMinTempK));
                    const double log_lim = std::log(S->sb_max_lateral_var);
                    const double thermal_prefactor = std::exp(std::clamp(log_tf, -log_lim, log_lim));

                    const double comp_prefactor = average_composition_values(
                        vol_fracs, S->sb_comp_prefactors, S->visc_avg_scheme);
                    const double eta_ref = S->sb_radial_table.evaluate(depth_m);

                    double eta_visc = thermal_prefactor * comp_prefactor * eta_ref;
                    eta_SI = eta_visc;

                    if (S->sb_drucker_prager) {
                        double P_plast = P_adi + (S->vp_use_dyn_p_plastic ? P_dyn_Pa : 0.0);
                        if (!S->vp_allow_neg_p) P_plast = std::max(P_plast, 0.0);

                        const double sy = compute_dp_yield_stress(
                            P_plast, S->cohesion[0][0], S->friction_rad[0][0],
                            S->yield_prefactor[0][0], S->max_yield[0][0]);
                        const double non_yield_stress = 2.0 * eta_visc * edot_ii;
                        if (non_yield_stress >= sy) {
                            eta_SI = compute_dp_viscosity(
                                sy, edot_ii, eta_visc,
                                S->vp_plastic_damper != 0, S->vp_plastic_damper_visc);
                        }
                        double eta_y_diag = sy / (2.0 * edot_ii);
                        sum_y_ratio += std::clamp(eta_visc, S->min_visc_Pas, S->max_visc_Pas) / std::max(eta_y_diag, 1e-30);
                        last_sigY_nd = sy / stress_scale;
                    }

                    eta_SI = std::clamp(eta_SI, S->min_visc_Pas, S->max_visc_Pas);
                } else {
                    /* MAT_MODEL_VISCO_PLASTIC */
                    const size_t n_tr = S->phase_depths_m.size();
                    for (size_t k = 0; k < n_tr; ++k) {
                        const double w = std::max(S->phase_widths_m[k], 1.0);
                        const double dz_clap = S->phase_clapeyrons[k] * (T_K - S->phase_temps_K[k]) / std::max(rhog, 1.0);
                        const double arg = std::clamp((depth_m - S->phase_depths_m[k] - dz_clap) / w, -40.0, 40.0);
                        X_phase[k] = 0.5 * (1.0 + std::tanh(arg));
                    }

                    double P_creep = P_adi + (S->vp_use_dyn_p_creep ? P_dyn_Pa : 0.0);
                    P_creep = std::max(P_creep, 0.0);
                    double P_plast = P_adi + (S->vp_use_dyn_p_plastic ? P_dyn_Pa : 0.0);
                    if (!S->vp_allow_neg_p) P_plast = std::max(P_plast, 0.0);

                    /* Optional strain weakening factors from E->trace.strain_el */
                    double sw_coh = 1.0, sw_fric = 1.0, sw_visc = 1.0;
                    if (S->vp_strain_weakening && E->control.tracer && E->trace.track_strain && E->trace.strain_el[m]) {
                        double eps = static_cast<double>(E->trace.strain_el[m][e]);
                        double frac = 0.0;
                        if (eps >= S->sw_end) frac = 1.0;
                        else if (eps > S->sw_start && S->sw_end > S->sw_start) {
                            frac = (eps - S->sw_start) / (S->sw_end - S->sw_start);
                        }
                        sw_coh  = 1.0 + frac * (S->sw_cohesion_fac - 1.0);
                        sw_fric = 1.0 + frac * (S->sw_friction_fac - 1.0);
                        sw_visc = 1.0 + frac * (S->sw_visc_fac - 1.0);
                    }

                    double gp_y_ratio = 0.0;
                    double gp_sigY_nd = 0.0;

                    for (int c = 0; c < S->n_comps; ++c) {
                        double eta_visc = eta0;

                        if (S->vp_flow_law == VP_FLOW_FRANK_KAMENETSKII) {
                            double dT_fk = std::max(S->fk_delta_T[c], 1.0);
                            double exponent = -std::log(std::max(S->fk_ratio[c], 1.0e-30)) *
                                              (T_K - S->fk_ref_T[c]) / dT_fk +
                                              S->fk_depth_scale[c] * depth_m;
                            eta_visc = S->fk_prefactor[c] * std::exp(std::clamp(exponent, -340.0, 340.0));
                        } else {
                            double eta_diff = kMaxSingleMechVisc;
                            double eta_disl = kMaxSingleMechVisc;

                            if (S->vp_flow_law != VP_FLOW_DISLOCATION) {
                                const double A = phase_average_log(S->diff_A[c], X_phase);
                                const double m_exp = phase_average_linear(S->diff_m[c], X_phase);
                                const double E_a = phase_average_linear(S->diff_E[c], X_phase);
                                const double V_a = phase_average_linear(S->diff_V[c], X_phase);
                                const double arg = std::clamp((E_a + P_creep * V_a) / (kGasConstant * T_K), -340.0, 340.0);
                                eta_diff = (0.5 / std::max(A, 1e-300)) *
                                           std::pow(S->vp_grain_size, m_exp) *
                                           std::exp(arg);
                                if (!std::isfinite(eta_diff) || eta_diff > kMaxSingleMechVisc) eta_diff = kMaxSingleMechVisc;
                            }

                            if (S->vp_flow_law != VP_FLOW_DIFFUSION) {
                                const double A = phase_average_log(S->disl_A[c], X_phase);
                                const double n_exp = std::max(phase_average_linear(S->disl_n[c], X_phase), 1.0);
                                const double E_a = phase_average_linear(S->disl_E[c], X_phase);
                                const double V_a = phase_average_linear(S->disl_V[c], X_phase);
                                const double arg = std::clamp((E_a + P_creep * V_a) / (n_exp * kGasConstant * T_K), -340.0, 340.0);
                                eta_disl = 0.5 * std::pow(std::max(A, 1e-300), -1.0 / n_exp) *
                                           std::pow(edot_ii, (1.0 - n_exp) / n_exp) *
                                           std::exp(arg);
                                if (!std::isfinite(eta_disl) || eta_disl > kMaxSingleMechVisc) eta_disl = kMaxSingleMechVisc;
                            }

                            if (S->vp_flow_law == VP_FLOW_DIFFUSION) eta_visc = eta_diff;
                            else if (S->vp_flow_law == VP_FLOW_DISLOCATION) eta_visc = eta_disl;
                            else if (S->vp_flow_law == VP_FLOW_MINIMUM) eta_visc = std::min(eta_diff, eta_disl);
                            else /* VP_FLOW_COMPOSITE */ {
                                /* Safe overflow-free harmonic sum: 1 / (1/a + 1/b) */
                                eta_visc = 1.0 / (1.0 / std::max(eta_diff, 1e-30) + 1.0 / std::max(eta_disl, 1e-30));
                            }
                        }

                        /* Optional Peierls creep in harmonic series */
                        if (S->vp_peierls_mode != VP_PEIERLS_OFF) {
                            const double pA = phase_average_log(S->peierls_A[c], X_phase);
                            const double pn = phase_average_linear(S->peierls_n[c], X_phase);
                            const double pE = phase_average_linear(S->peierls_E[c], X_phase);
                            const double pV = phase_average_linear(S->peierls_V[c], X_phase);
                            const double ps = phase_average_linear(S->peierls_stress[c], X_phase);
                            const double pp = phase_average_linear(S->peierls_p[c], X_phase);
                            const double pq = phase_average_linear(S->peierls_q[c], X_phase);
                            const double pg = phase_average_linear(S->peierls_gamma[c], X_phase);
                            const double pc = phase_average_linear(S->peierls_cutoff[c], X_phase);

                            double eta_peierls = (S->vp_peierls_mode == VP_PEIERLS_EXACT)
                                ? compute_peierls_exact(edot_ii, P_creep, T_K, pA, pn, pE, pV, ps, pp, pq, pg, pc)
                                : compute_peierls_approx(edot_ii, P_creep, T_K, pA, pn, pE, pV, ps, pp, pq, pg);
                            eta_visc = 1.0 / (1.0 / std::max(eta_visc, 1e-30) + 1.0 / std::max(eta_peierls, 1e-30));
                        }

                        /* Viscous strain weakening */
                        eta_visc *= sw_visc;

                        double eta_eff = eta_visc;
                        if (S->vp_yield_mech != VP_YIELD_NONE) {
                            const double coh = phase_average_linear(S->cohesion[c], X_phase) * sw_coh;
                            const double fric = phase_average_linear(S->friction_rad[c], X_phase) * sw_fric;
                            const double ypre = phase_average_linear(S->yield_prefactor[c], X_phase);
                            const double myld = phase_average_linear(S->max_yield[c], X_phase);

                            const double sy = compute_dp_yield_stress(P_plast, coh, fric, ypre, myld);
                            if (S->vp_yield_mech == VP_YIELD_LIMITER) {
                                const double ny = S->limiter_expt[c];
                                const double eta_lim = (sy / (2.0 * S->vp_ref_strain_rate)) *
                                                       std::pow(edot_ii / S->vp_ref_strain_rate, 1.0 / ny - 1.0);
                                eta_eff = 1.0 / (1.0 / std::max(eta_lim, 1e-30) + 1.0 / std::max(eta_visc, 1e-30));
                            } else {
                                const double non_yield_stress = 2.0 * eta_visc * edot_ii;
                                if (non_yield_stress >= sy) {
                                    eta_eff = compute_dp_viscosity(
                                        sy, edot_ii, eta_visc,
                                        S->vp_plastic_damper != 0, S->vp_plastic_damper_visc);
                                }
                            }
                            if (write_yield_diag && vol_fracs[c] > 0.0) {
                                double eta_y_diag = sy / (2.0 * edot_ii);
                                double eta_min_c = phase_average_log(S->vp_min_visc[c], X_phase);
                                double eta_max_c = phase_average_log(S->vp_max_visc[c], X_phase);
                                gp_y_ratio += vol_fracs[c] * (std::clamp(eta_visc, eta_min_c, eta_max_c) / std::max(eta_y_diag, 1e-30));
                                gp_sigY_nd += vol_fracs[c] * (sy / stress_scale);
                            }
                        }

                        const double eta_min_c = phase_average_log(S->vp_min_visc[c], X_phase);
                        const double eta_max_c = phase_average_log(S->vp_max_visc[c], X_phase);
                        comp_viscs[c] = std::clamp(eta_eff, eta_min_c, eta_max_c);
                    }

                    eta_SI = average_composition_values(vol_fracs, comp_viscs, S->visc_avg_scheme);
                    sum_y_ratio += gp_y_ratio;
                    last_sigY_nd = gp_sigY_nd;
                }

                /* Convert SI viscosity [Pa*s] -> CitcomS dimensionless viscosity */
                evisc[m][(e - 1) * vpts + jj] = static_cast<float>(eta_SI / eta0);
            } /* end Gauss points jj */

            if (write_yield_diag) {
                eetty[m][e] = static_cast<float>(sum_y_ratio / static_cast<double>(vpts));
                esigY[m][e] = static_cast<float>(last_sigY_nd);
            }
        } /* end elements e */
    } /* end caps m */

    if (write_yield_diag) {
        viscy_from_element_to_nodes(E, eetty, E->VIY[E->mesh.levmax], E->mesh.levmax);
        viscy_from_element_to_nodes(E, esigY, E->SIGY[E->mesh.levmax], E->mesh.levmax);
        for (int m = 1; m <= caps; ++m) {
            std::free(eetty[m]);
            std::free(esigY[m]);
        }
    }
}

/* =========================================================================
 * Phase 4: Perple_X 2D (T, P) Thermodynamic EOS Buoyancy
 * ========================================================================= */

int material_model_compute_buoyancy_perplex(struct All_variables *E, double **buoy) {
    if (!material_model_eos_is_perplex(E)) return 0;

    MaterialModelState *S = E->mat_model;
    const int caps = E->sphere.caps_per_proc;
    const int nno = E->lmesh.nno;
    const int noz = E->lmesh.noz;
    const int nzs = E->lmesh.nzs;
    const double Ra = static_cast<double>(E->control.Atemp);
    const double rho0 = static_cast<double>(E->data.density);
    const double alpha0 = static_cast<double>(E->data.therm_exp);
    const double dT = get_effective_delta_T(E);
    const double inv_drho_scale = 1.0 / std::max(rho0 * alpha0 * dT, 1e-30);
    const double T_adi_surf = E->refstate.gT_adi[E->mesh.noz];
    const size_t n_tables = S->perplex_tables.size();

    std::vector<double> mass_fracs(static_cast<size_t>(S->n_comps), 0.0);
    std::vector<double> vol_fracs(static_cast<size_t>(S->n_comps), 0.0);
    std::vector<double> comp_dens(static_cast<size_t>(S->n_comps), rho0);

    for (int m = 1; m <= caps; ++m) {
        for (int i = 1; i <= nno; ++i) {
            const int nz = ((i - 1) % noz) + 1;
            const int gz = nzs + nz - 1;
            if (gz > E->control.remove_buoyancy_above_znode) {
                buoy[m][i] = 0.0;
                continue;
            }

            const double P_adi = E->refstate.P_adi[nz];
            const double T_adi = E->refstate.T_adi[nz];
            const double T_K = compute_T_K_from_nd(E, E->T[m][i], P_adi, T_adi, T_adi_surf);

            double rho_node = 0.0;
            if (n_tables == 1) {
                rho_node = S->perplex_tables[0].density(T_K, P_adi);
            } else {
                get_composition_fractions_at_node(E, m, i, S->n_comps, mass_fracs);
                for (int c = 0; c < S->n_comps; ++c) {
                    comp_dens[c] = S->perplex_tables[c].density(T_K, P_adi);
                }
                convert_mass_to_volume_fractions(mass_fracs, comp_dens, vol_fracs);
                for (int c = 0; c < S->n_comps; ++c) {
                    rho_node += vol_fracs[c] * comp_dens[c];
                }
            }

            const double rho_ref = (nz < static_cast<int>(S->perplex_ref_rho_local.size()))
                                   ? S->perplex_ref_rho_local[nz]
                                   : (E->refstate.rho[nz] * rho0);
            /* Positive buoyancy = upward force (hot / light material has rho_node < rho_ref) */
            double b = -Ra * (rho_node - rho_ref) * inv_drho_scale;
            /* If a single Perple_X table is combined with legacy chemical buoyancy_ratio, add chemical term */
            if (n_tables == 1 && E->control.tracer && E->composition.ichemical_buoyancy) {
                for (int p = 0; p < E->composition.ncomp; ++p) {
                    b -= E->composition.buoyancy_ratio[p] * Ra * E->composition.comp_node[m][p][i];
                }
            }
            buoy[m][i] = b;
        }
    }
    return 1;
}
