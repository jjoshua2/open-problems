#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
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

// 12x12 periodic square lattice, 63 up + 63 dn, attractive Hubbard U = -8, t = 1.
static constexpr int LX = 12;
static constexpr int LY = 12;
static constexpr int NS = LX * LY; // 144
static constexpr int NE = 63;      // 63 up, 63 dn
static constexpr double T_HOP = 1.0;
static constexpr double U_INT = -8.0;
static constexpr double N_BAR = 2.0 * NE / double(NS); // 0.875
static constexpr int NDIST = 28;   // 0 <= dy <= dx <= 6
// Parameter layout (total 136):
// [0..26]   : f_pair[1..27] (f_pair[0] = 1.0 fixed)
// [27]      : g_gutz (Gutzwiller on doublons d_i)
// [28..54]  : v_n[1..27] (0.5 * sum_{i!=j} v_n[d] (n_i - n_bar)(n_j - n_bar))
// [55..81]  : v_s[1..27] (0.5 * sum_{i!=j} v_s[d] s_i s_j)
// [82..108] : v_p[1..27] (0.5 * sum_{i!=j} v_p[d] p_i p_j, p_i = s_i^2)
// [109..135]: v_c[1..27] (sum_{i!=j} v_c[d] (n_i - n_bar) p_j)
static constexpr int NPARAM = 27 + 1 + 27 * 4; // 136

struct Lattice {
    int nbr[NS][4];
    int dist_id[NS][NS];

    Lattice() {
        int dmap[7][7];
        int id = 0;
        for (int dx = 0; dx <= 6; ++dx)
            for (int dy = 0; dy <= dx; ++dy)
                dmap[dx][dy] = id++;
        for (int x = 0; x < LX; ++x) {
            for (int y = 0; y < LY; ++y) {
                int i = x * LY + y;
                nbr[i][0] = ((x + 1) % LX) * LY + y;
                nbr[i][1] = ((x + LX - 1) % LX) * LY + y;
                nbr[i][2] = x * LY + ((y + 1) % LY);
                nbr[i][3] = x * LY + ((y + LY - 1) % LY);
                for (int x2 = 0; x2 < LX; ++x2) {
                    for (int y2 = 0; y2 < LY; ++y2) {
                        int j = x2 * LY + y2;
                        int dx = std::abs(x - x2);
                        if (dx > 6) dx = 12 - dx;
                        int dy = std::abs(y - y2);
                        if (dy > 6) dy = 12 - dy;
                        if (dy > dx) std::swap(dx, dy);
                        dist_id[i][j] = dmap[dx][dy];
                    }
                }
            }
        }
    }
};

static const Lattice LAT;

struct Params {
    double f_pair[NDIST];
    double g_gutz;
    double v_n[NDIST];
    double v_s[NDIST];
    double v_p[NDIST];
    double v_c[NDIST];

    Params() {
        std::memset(this, 0, sizeof(Params));
        f_pair[0] = 1.0;
        // Reasonable s-wave attractive Hubbard initial guess
        f_pair[1] = 0.15;  // (1,0)
        f_pair[2] = 0.05;  // (1,1)
        f_pair[3] = 0.03;  // (2,0)
        g_gutz = 0.8;      // favors doublons (U = -8)
        v_n[1] = -0.05;    // slight NN repulsion between pairs
        v_s[1] = -0.15;    // AF correlation for broken pairs
    }

    void to_vec(std::vector<double>& out) const {
        out.resize(NPARAM);
        int p = 0;
        for (int d = 1; d < NDIST; ++d) out[p++] = f_pair[d];
        out[p++] = g_gutz;
        for (int d = 1; d < NDIST; ++d) out[p++] = v_n[d];
        for (int d = 1; d < NDIST; ++d) out[p++] = v_s[d];
        for (int d = 1; d < NDIST; ++d) out[p++] = v_p[d];
        for (int d = 1; d < NDIST; ++d) out[p++] = v_c[d];
    }

    void from_vec(const std::vector<double>& v) {
        int p = 0;
        f_pair[0] = 1.0;
        for (int d = 1; d < NDIST; ++d) f_pair[d] = v[p++];
        g_gutz = v[p++];
        v_n[0] = v_s[0] = v_p[0] = v_c[0] = 0.0;
        for (int d = 1; d < NDIST; ++d) v_n[d] = v[p++];
        for (int d = 1; d < NDIST; ++d) v_s[d] = v[p++];
        for (int d = 1; d < NDIST; ++d) v_p[d] = v[p++];
        for (int d = 1; d < NDIST; ++d) v_c[d] = v[p++];
    }

    bool save(const std::string& path) const {
        std::ofstream f(path);
        if (!f) return false;
        f << std::setprecision(17);
        std::vector<double> v;
        to_vec(v);
        for (int i = 0; i < NPARAM; ++i) f << v[i] << "\n";
        return true;
    }

    bool load(const std::string& path) {
        std::ifstream f(path);
        if (!f) return false;
        std::vector<double> v(NPARAM);
        for (int i = 0; i < NPARAM; ++i) {
            if (!(f >> v[i])) return false;
        }
        from_vec(v);
        return true;
    }
};

// Exact dense matrix inverse + log|det| + sign via Gaussian elimination with partial pivoting
static bool invert_matrix(const double* A, double* invA, double& logabsdet, int& sign) {
    double M[NE][NE];
    double I[NE][NE];
    for (int r = 0; r < NE; ++r) {
        for (int c = 0; c < NE; ++c) {
            M[r][c] = A[r * NE + c];
            I[r][c] = (r == c) ? 1.0 : 0.0;
        }
    }
    logabsdet = 0.0;
    sign = 1;
    for (int col = 0; col < NE; ++col) {
        int piv = col;
        double maxv = std::abs(M[col][col]);
        for (int r = col + 1; r < NE; ++r) {
            double v = std::abs(M[r][col]);
            if (v > maxv) { maxv = v; piv = r; }
        }
        if (maxv < 1e-14) return false;
        if (piv != col) {
            sign = -sign;
            for (int c = col; c < NE; ++c) std::swap(M[col][c], M[piv][c]);
            for (int c = 0; c < NE; ++c) std::swap(I[col][c], I[piv][c]);
        }
        double diag = M[col][col];
        if (diag < 0.0) sign = -sign;
        logabsdet += std::log(std::abs(diag));
        double invd = 1.0 / diag;
        for (int c = col; c < NE; ++c) M[col][c] *= invd;
        for (int c = 0; c < NE; ++c) I[col][c] *= invd;
        for (int r = 0; r < NE; ++r) {
            if (r == col) continue;
            double f = M[r][col];
            if (f == 0.0) continue;
            for (int c = col; c < NE; ++c) M[r][c] -= f * M[col][c];
            for (int c = 0; c < NE; ++c) I[r][c] -= f * I[col][c];
        }
    }
    for (int r = 0; r < NE; ++r)
        for (int c = 0; c < NE; ++c)
            invA[r * NE + c] = I[r][c];
    return true;
}

struct Walker {
    int r_up[NE];       // site of k-th up electron
    int r_dn[NE];       // site of k-th dn electron
    int occ_up[NS];     // -1 if empty, else k in 0..NE-1
    int occ_dn[NS];     // -1 if empty, else k in 0..NE-1
    double W[NE * NE];  // F^{-1}, row-major: W[c * NE + r] = (F^{-1})_{c, r}
    double logabsdet;
    int det_sign;
    // Jastrow cached fields:
    // phi_n[i] = sum_{j != i} v_n[d(i,j)] (n_j - N_BAR)
    // phi_s[i] = sum_{j != i} v_s[d(i,j)] s_j
    // phi_p[i] = sum_{j != i} v_p[d(i,j)] p_j
    // phi_cn[i] = sum_{j != i} v_c[d(i,j)] p_j         (multiplies (n_i - N_BAR))
    // phi_cp[i] = sum_{j != i} v_c[d(i,j)] (n_j - N_BAR) (multiplies p_i)
    double phi_n[NS], phi_s[NS], phi_p[NS], phi_cn[NS], phi_cp[NS];
    double J_val;
    int n_doublon;

    inline double site_n(int i) const { return (occ_up[i] >= 0 ? 1.0 : 0.0) + (occ_dn[i] >= 0 ? 1.0 : 0.0); }
    inline double site_s(int i) const { return (occ_up[i] >= 0 ? 1.0 : 0.0) - (occ_dn[i] >= 0 ? 1.0 : 0.0); }
    inline double site_p(int i) const { return ((occ_up[i] >= 0) != (occ_dn[i] >= 0)) ? 1.0 : 0.0; }
    inline int site_d(int i) const { return (occ_up[i] >= 0 && occ_dn[i] >= 0) ? 1 : 0; }

    bool rebuild(const Params& P) {
        double F[NE * NE];
        for (int r = 0; r < NE; ++r) {
            int su = r_up[r];
            for (int c = 0; c < NE; ++c) {
                F[r * NE + c] = P.f_pair[LAT.dist_id[su][r_dn[c]]];
            }
        }
        if (!invert_matrix(F, W, logabsdet, det_sign)) return false;

        n_doublon = 0;
        double nv[NS], sv[NS], pv[NS];
        for (int i = 0; i < NS; ++i) {
            nv[i] = site_n(i) - N_BAR;
            sv[i] = site_s(i);
            pv[i] = site_p(i);
            n_doublon += site_d(i);
        }
        double jsum_n = 0.0, jsum_s = 0.0, jsum_p = 0.0, jsum_c = 0.0;
        for (int i = 0; i < NS; ++i) {
            double fn = 0.0, fs = 0.0, fp = 0.0, fcn = 0.0, fcp = 0.0;
            for (int j = 0; j < NS; ++j) {
                if (i == j) continue;
                int d = LAT.dist_id[i][j];
                fn += P.v_n[d] * nv[j];
                fs += P.v_s[d] * sv[j];
                fp += P.v_p[d] * pv[j];
                fcn += P.v_c[d] * pv[j];
                fcp += P.v_c[d] * nv[j];
            }
            phi_n[i] = fn;
            phi_s[i] = fs;
            phi_p[i] = fp;
            phi_cn[i] = fcn;
            phi_cp[i] = fcp;
            jsum_n += nv[i] * fn;
            jsum_s += sv[i] * fs;
            jsum_p += pv[i] * fp;
            jsum_c += nv[i] * fcn;
        }
        J_val = P.g_gutz * n_doublon + 0.5 * (jsum_n + jsum_s + jsum_p) + jsum_c;
        return true;
    }

    // Compute exact delta_J for moving spin (is_up=true for up, false for dn) from site a to site b
    inline double delta_J_hop(const Params& P, bool is_up, int a, int b) const {
        double dn_a = -1.0, dn_b = +1.0;
        double ds_a = is_up ? -1.0 : +1.0;
        double ds_b = is_up ? +1.0 : -1.0;
        int other_a = is_up ? (occ_dn[a] >= 0 ? 1 : 0) : (occ_up[a] >= 0 ? 1 : 0);
        int other_b = is_up ? (occ_dn[b] >= 0 ? 1 : 0) : (occ_up[b] >= 0 ? 1 : 0);
        // Before: a had (this=1, other=other_a) -> d_a = other_a, p_a = 1 - other_a
        // After:  a has (this=0, other=other_a) -> d_a' = 0, p_a' = other_a => dd_a = -other_a, dp_a = 2*other_a - 1
        // Before: b had (this=0, other=other_b) -> d_b = 0, p_b = other_b
        // After:  b has (this=1, other=other_b) -> d_b' = other_b, p_b' = 1 - other_b => dd_b = +other_b, dp_b = 1 - 2*other_b
        int dd = other_b - other_a;
        double dp_a = 2.0 * other_a - 1.0;
        double dp_b = 1.0 - 2.0 * other_b;

        int dab = LAT.dist_id[a][b];
        double dJ = P.g_gutz * dd;
        dJ += dn_a * phi_n[a] + dn_b * phi_n[b] + P.v_n[dab] * dn_a * dn_b;
        dJ += ds_a * phi_s[a] + ds_b * phi_s[b] + P.v_s[dab] * ds_a * ds_b;
        dJ += dp_a * phi_p[a] + dp_b * phi_p[b] + P.v_p[dab] * dp_a * dp_b;
        // Cross term: sum_{i!=j} v_c[d(i,j)] (n_i - N_BAR) p_j
        dJ += dn_a * phi_cn[a] + dn_b * phi_cn[b] + dp_a * phi_cp[a] + dp_b * phi_cp[b]
              + P.v_c[dab] * (dn_a * dp_b + dn_b * dp_a);
        return dJ;
    }

    inline double det_ratio_up(const Params& P, int ku, int b) const {
        double r = 0.0;
        for (int c = 0; c < NE; ++c) {
            r += P.f_pair[LAT.dist_id[b][r_dn[c]]] * W[c * NE + ku];
        }
        return r;
    }

    inline double det_ratio_dn(const Params& P, int kd, int b) const {
        double r = 0.0;
        const double* Wrow = &W[kd * NE];
        for (int row = 0; row < NE; ++row) {
            r += Wrow[row] * P.f_pair[LAT.dist_id[r_up[row]][b]];
        }
        return r;
    }

    // Apply accepted single-electron hop (a -> b)
    void apply_hop(const Params& P, bool is_up, int k, int a, int b, double ratio_det, double dJ) {
        double dn_a = -1.0, dn_b = +1.0;
        double ds_a = is_up ? -1.0 : +1.0;
        double ds_b = is_up ? +1.0 : -1.0;
        int other_a = is_up ? (occ_dn[a] >= 0 ? 1 : 0) : (occ_up[a] >= 0 ? 1 : 0);
        int other_b = is_up ? (occ_dn[b] >= 0 ? 1 : 0) : (occ_up[b] >= 0 ? 1 : 0);
        int dd = other_b - other_a;
        double dp_a = 2.0 * other_a - 1.0;
        double dp_b = 1.0 - 2.0 * other_b;

        if (is_up) {
            // Update row k of F: delta_row[c] = F[b, r_dn[c]] - F[a, r_dn[c]]
            // u[j] = sum_c F[b, r_dn[c]] * W[c, j]  (so (delta_row * W)[j] = u[j] - delta_{j,k})
            double inv_r = 1.0 / ratio_det;
            double u[NE];
            double fnew[NE];
            for (int c = 0; c < NE; ++c) fnew[c] = P.f_pair[LAT.dist_id[b][r_dn[c]]];
            for (int j = 0; j < NE; ++j) {
                double s = 0.0;
                for (int c = 0; c < NE; ++c) s += fnew[c] * W[c * NE + j];
                u[j] = (j == k) ? (s - 1.0) * inv_r : s * inv_r;
            }
            for (int c = 0; c < NE; ++c) {
                double wck = W[c * NE + k];
                double* Wrow = &W[c * NE];
                for (int j = 0; j < NE; ++j) {
                    Wrow[j] -= wck * u[j];
                }
            }
            occ_up[a] = -1;
            occ_up[b] = k;
            r_up[k] = b;
        } else {
            // Update col k of F: delta_col[r] = F[r_up[r], b] - F[r_up[r], a]
            double inv_r = 1.0 / ratio_det;
            double v[NE];
            double fnew[NE];
            for (int r = 0; r < NE; ++r) fnew[r] = P.f_pair[LAT.dist_id[r_up[r]][b]];
            for (int i = 0; i < NE; ++i) {
                double s = 0.0;
                const double* Wrow = &W[i * NE];
                for (int r = 0; r < NE; ++r) s += Wrow[r] * fnew[r];
                v[i] = (i == k) ? (s - 1.0) * inv_r : s * inv_r;
            }
            double Wk[NE];
            for (int j = 0; j < NE; ++j) Wk[j] = W[k * NE + j];
            for (int i = 0; i < NE; ++i) {
                double vi = v[i];
                double* Wrow = &W[i * NE];
                for (int j = 0; j < NE; ++j) {
                    Wrow[j] -= vi * Wk[j];
                }
            }
            occ_dn[a] = -1;
            occ_dn[b] = k;
            r_dn[k] = b;
        }

        if (ratio_det < 0.0) det_sign = -det_sign;
        logabsdet += std::log(std::abs(ratio_det));
        n_doublon += dd;
        J_val += dJ;

        // Update Jastrow fields for all j != a, b
        for (int j = 0; j < NS; ++j) {
            if (j != a) {
                int da = LAT.dist_id[j][a];
                phi_n[j] += P.v_n[da] * dn_a;
                phi_s[j] += P.v_s[da] * ds_a;
                phi_p[j] += P.v_p[da] * dp_a;
                phi_cn[j] += P.v_c[da] * dp_a;
                phi_cp[j] += P.v_c[da] * dn_a;
            }
            if (j != b) {
                int db = LAT.dist_id[j][b];
                phi_n[j] += P.v_n[db] * dn_b;
                phi_s[j] += P.v_s[db] * ds_b;
                phi_p[j] += P.v_p[db] * dp_b;
                phi_cn[j] += P.v_c[db] * dp_b;
                phi_cp[j] += P.v_c[db] * dn_b;
            }
        }
    }

    // Exact host local energy E_loc^{(0)}(x)
    double local_energy_host(const Params& P) const {
        double E = U_INT * n_doublon;
        for (int ku = 0; ku < NE; ++ku) {
            int a = r_up[ku];
            for (int dir = 0; dir < 4; ++dir) {
                int b = LAT.nbr[a][dir];
                if (occ_up[b] >= 0) continue;
                double rdet = det_ratio_up(P, ku, b);
                double dJ = delta_J_hop(P, true, a, b);
                E -= T_HOP * rdet * std::exp(dJ);
            }
        }
        for (int kd = 0; kd < NE; ++kd) {
            int a = r_dn[kd];
            for (int dir = 0; dir < 4; ++dir) {
                int b = LAT.nbr[a][dir];
                if (occ_dn[b] >= 0) continue;
                double rdet = det_ratio_dn(P, kd, b);
                double dJ = delta_J_hop(P, false, a, b);
                E -= T_HOP * rdet * std::exp(dJ);
            }
        }
        return E;
    }

    // Exact 1-step Lanczos local energy for psi_1(x) = psi_0(x) * (1 + alpha * (E_loc0(x) - E_shift))
    // Also returns E_loc0(x) via out parameter.
    double local_energy_lanczos(const Params& P, double alpha, double E_shift, bool use_exp, double& eloc0_out) const {
        double E0 = local_energy_host(P);
        eloc0_out = E0;
        double f0 = use_exp ? std::exp(alpha * (E0 - E_shift)) : (1.0 + alpha * (E0 - E_shift));
        double E1 = U_INT * n_doublon;
        Walker tmp;
        for (int ku = 0; ku < NE; ++ku) {
            int a = r_up[ku];
            for (int dir = 0; dir < 4; ++dir) {
                int b = LAT.nbr[a][dir];
                if (occ_up[b] >= 0) continue;
                double rdet = det_ratio_up(P, ku, b);
                if (std::abs(rdet) < 1e-13) continue;
                double dJ = delta_J_hop(P, true, a, b);
                tmp = *this;
                tmp.apply_hop(P, true, ku, a, b, rdet, dJ);
                double E0_p = tmp.local_energy_host(P);
                double fp = use_exp ? std::exp(alpha * (E0_p - E_shift)) : (1.0 + alpha * (E0_p - E_shift));
                E1 -= T_HOP * rdet * std::exp(dJ) * (fp / f0);
            }
        }
        for (int kd = 0; kd < NE; ++kd) {
            int a = r_dn[kd];
            for (int dir = 0; dir < 4; ++dir) {
                int b = LAT.nbr[a][dir];
                if (occ_dn[b] >= 0) continue;
                double rdet = det_ratio_dn(P, kd, b);
                if (std::abs(rdet) < 1e-13) continue;
                double dJ = delta_J_hop(P, false, a, b);
                tmp = *this;
                tmp.apply_hop(P, false, kd, a, b, rdet, dJ);
                double E0_p = tmp.local_energy_host(P);
                double fp = use_exp ? std::exp(alpha * (E0_p - E_shift)) : (1.0 + alpha * (E0_p - E_shift));
                E1 -= T_HOP * rdet * std::exp(dJ) * (fp / f0);
            }
        }
        return E1;
    }

    // Exact log-derivatives O_k(x) = d log psi_0 / d theta_k
    void grad_log_psi(double* O) const {
        std::memset(O, 0, sizeof(double) * NPARAM);
        // [0..26]: f_pair[1..27]
        for (int r = 0; r < NE; ++r) {
            int su = r_up[r];
            for (int c = 0; c < NE; ++c) {
                int d = LAT.dist_id[su][r_dn[c]];
                if (d > 0) O[d - 1] += W[c * NE + r];
            }
        }
        // [27]: g_gutz
        O[27] = double(n_doublon);
        // Jastrow features
        double nv[NS], sv[NS], pv[NS];
        for (int i = 0; i < NS; ++i) {
            nv[i] = site_n(i) - N_BAR;
            sv[i] = site_s(i);
            pv[i] = site_p(i);
        }
        for (int i = 0; i < NS; ++i) {
            for (int j = i + 1; j < NS; ++j) {
                int d = LAT.dist_id[i][j];
                // 0.5 * sum_{i!=j} = sum_{i<j}
                O[28 + (d - 1)] += nv[i] * nv[j];
                O[55 + (d - 1)] += sv[i] * sv[j];
                O[82 + (d - 1)] += pv[i] * pv[j];
                // cross term: sum_{i!=j} v_c[d] nv[i] pv[j] = sum_{i<j} (nv[i]*pv[j] + nv[j]*pv[i])
                O[109 + (d - 1)] += nv[i] * pv[j] + nv[j] * pv[i];
            }
        }
    }

    // Sorted Fock sign relative to canonical sorted (r_up, r_dn) ordering:
    // psi_canonical(x) = perm_sign(r_up) * perm_sign(r_dn) * det_sign * exp(logabsdet + J_val)
    int canonical_sign() const {
        auto inv_parity = [](const int* arr) {
            int inv = 0;
            for (int i = 0; i < NE; ++i)
                for (int j = i + 1; j < NE; ++j)
                    if (arr[i] > arr[j]) inv ^= 1;
            return inv ? -1 : 1;
        };
        return det_sign * inv_parity(r_up) * inv_parity(r_dn);
    }

    void init_random_paired(std::mt19937_64& rng, const Params& P) {
        std::vector<int> sites(NS);
        std::iota(sites.begin(), sites.end(), 0);
        for (int attempt = 0; attempt < 200; ++attempt) {
            std::shuffle(sites.begin(), sites.end(), rng);
            std::fill(occ_up, occ_up + NS, -1);
            std::fill(occ_dn, occ_dn + NS, -1);
            // Put 60 pairs + 3 broken pairs for a good nonsingular starting point
            for (int k = 0; k < NE; ++k) {
                r_up[k] = sites[k];
                occ_up[sites[k]] = k;
                int sdn = (k < NE - 3) ? sites[k] : sites[k + 3];
                r_dn[k] = sdn;
                occ_dn[sdn] = k;
            }
            if (rebuild(P)) return;
        }
        std::cerr << "Failed to initialize nonsingular walker!\n";
        std::exit(1);
    }
};

// Perform one Metropolis sweep for host psi_0: single-electron hops + pair hops + spin exchanges
static void metropolis_sweep_host(Walker& w, const Params& P, std::mt19937_64& rng,
                                  int& acc_single, int& prop_single,
                                  int& acc_pair, int& prop_pair) {
    std::uniform_real_distribution<double> U01(0.0, 1.0);
    // 1) NE single-electron nearest-neighbor hop proposals
    for (int step = 0; step < NE; ++step) {
        bool is_up = (rng() & 1);
        int k = int(rng() % NE);
        int a = is_up ? w.r_up[k] : w.r_dn[k];
        int b = LAT.nbr[a][rng() & 3];
        if ((is_up ? w.occ_up[b] : w.occ_dn[b]) >= 0) continue;
        prop_single++;
        double rdet = is_up ? w.det_ratio_up(P, k, b) : w.det_ratio_dn(P, k, b);
        if (std::abs(rdet) < 1e-13) continue;
        double dJ = w.delta_J_hop(P, is_up, a, b);
        double log_prob = 2.0 * (std::log(std::abs(rdet)) + dJ);
        if (log_prob >= 0.0 || std::log(U01(rng)) < log_prob) {
            w.apply_hop(P, is_up, k, a, b, rdet, dJ);
            acc_single++;
        }
    }
    // 2) NE/2 pair-hop proposals (doublon at i -> empty site j, either NN or random empty site)
    for (int step = 0; step < NE / 2; ++step) {
        int ku = int(rng() % NE);
        int a = w.r_up[ku];
        int kd = w.occ_dn[a];
        if (kd < 0) continue; // not a doublon
        int b;
        if (rng() & 1) {
            b = LAT.nbr[a][rng() & 3];
        } else {
            b = int(rng() % NS);
        }
        if (w.occ_up[b] >= 0 || w.occ_dn[b] >= 0) continue; // not an empty site
        prop_pair++;
        double r1 = w.det_ratio_up(P, ku, b);
        if (std::abs(r1) < 1e-13) continue;
        double dJ1 = w.delta_J_hop(P, true, a, b);
        Walker tmp = w;
        tmp.apply_hop(P, true, ku, a, b, r1, dJ1);
        double r2 = tmp.det_ratio_dn(P, kd, b);
        if (std::abs(r2) < 1e-13) continue;
        double dJ2 = tmp.delta_J_hop(P, false, a, b);
        double log_prob = 2.0 * (std::log(std::abs(r1 * r2)) + dJ1 + dJ2);
        if (log_prob >= 0.0 || std::log(U01(rng)) < log_prob) {
            tmp.apply_hop(P, false, kd, a, b, r2, dJ2);
            w = tmp;
            acc_pair++;
        }
    }
}

// Perform one Metropolis sweep for Lanczos state psi_1(x) = psi_0(x) * (1 + alpha * (E0(x) - E_shift))
static void metropolis_sweep_lanczos(Walker& w, const Params& P, double alpha, double E_shift, bool use_exp,
                                     double& cur_E0, std::mt19937_64& rng,
                                     int& acc, int& prop) {
    std::uniform_real_distribution<double> U01(0.0, 1.0);
    // Mix of single-electron hops and pair hops
    for (int step = 0; step < 36; ++step) {
        if (step % 3 != 0) {
            // Single-electron NN hop
            bool is_up = (rng() & 1);
            int k = int(rng() % NE);
            int a = is_up ? w.r_up[k] : w.r_dn[k];
            int b = LAT.nbr[a][rng() & 3];
            if ((is_up ? w.occ_up[b] : w.occ_dn[b]) >= 0) continue;
            prop++;
            double rdet = is_up ? w.det_ratio_up(P, k, b) : w.det_ratio_dn(P, k, b);
            if (std::abs(rdet) < 1e-13) continue;
            double dJ = w.delta_J_hop(P, is_up, a, b);
            // Quick host-level reject if extremely unlikely (not exact, so don't shortcut; just eval E0_p)
            Walker tmp = w;
            tmp.apply_hop(P, is_up, k, a, b, rdet, dJ);
            double E0_p = tmp.local_energy_host(P);
            double f0 = use_exp ? std::exp(alpha * (cur_E0 - E_shift)) : (1.0 + alpha * (cur_E0 - E_shift));
            double fp = use_exp ? std::exp(alpha * (E0_p - E_shift)) : (1.0 + alpha * (E0_p - E_shift));
            if (std::abs(fp) < 1e-13) continue;
            double log_prob = 2.0 * (std::log(std::abs(rdet)) + dJ + std::log(std::abs(fp / f0)));
            if (log_prob >= 0.0 || std::log(U01(rng)) < log_prob) {
                w = tmp;
                cur_E0 = E0_p;
                acc++;
            }
        } else {
            // Pair hop
            int ku = int(rng() % NE);
            int a = w.r_up[ku];
            int kd = w.occ_dn[a];
            if (kd < 0) continue;
            int b = (rng() & 1) ? LAT.nbr[a][rng() & 3] : int(rng() % NS);
            if (w.occ_up[b] >= 0 || w.occ_dn[b] >= 0) continue;
            prop++;
            double r1 = w.det_ratio_up(P, ku, b);
            if (std::abs(r1) < 1e-13) continue;
            double dJ1 = w.delta_J_hop(P, true, a, b);
            Walker tmp = w;
            tmp.apply_hop(P, true, ku, a, b, r1, dJ1);
            double r2 = tmp.det_ratio_dn(P, kd, b);
            if (std::abs(r2) < 1e-13) continue;
            double dJ2 = tmp.delta_J_hop(P, false, a, b);
            tmp.apply_hop(P, false, kd, a, b, r2, dJ2);
            double E0_p = tmp.local_energy_host(P);
            double f0 = use_exp ? std::exp(alpha * (cur_E0 - E_shift)) : (1.0 + alpha * (cur_E0 - E_shift));
            double fp = use_exp ? std::exp(alpha * (E0_p - E_shift)) : (1.0 + alpha * (E0_p - E_shift));
            if (std::abs(fp) < 1e-13) continue;
            double log_prob = 2.0 * (std::log(std::abs(r1 * r2)) + dJ1 + dJ2 + std::log(std::abs(fp / f0)));
            if (log_prob >= 0.0 || std::log(U01(rng)) < log_prob) {
                w = tmp;
                cur_E0 = E0_p;
                acc++;
            }
        }
    }
}

// Solve symmetric positive-definite linear system A x = b via Cholesky (fallback Gaussian elim)
static bool solve_linear(std::vector<double> A, std::vector<double> b, std::vector<double>& x, int n) {
    x.assign(n, 0.0);
    for (int col = 0; col < n; ++col) {
        int piv = col;
        double maxv = std::abs(A[col * n + col]);
        for (int r = col + 1; r < n; ++r) {
            double v = std::abs(A[r * n + col]);
            if (v > maxv) { maxv = v; piv = r; }
        }
        if (maxv < 1e-15) return false;
        if (piv != col) {
            for (int c = col; c < n; ++c) std::swap(A[col * n + c], A[piv * n + c]);
            std::swap(b[col], b[piv]);
        }
        double invd = 1.0 / A[col * n + col];
        for (int r = col + 1; r < n; ++r) {
            double f = A[r * n + col] * invd;
            if (f == 0.0) continue;
            for (int c = col; c < n; ++c) A[r * n + c] -= f * A[col * n + c];
            b[r] -= f * b[col];
        }
    }
    for (int r = n - 1; r >= 0; --r) {
        double s = b[r];
        for (int c = r + 1; c < n; ++c) s -= A[r * n + c] * x[c];
        x[r] = s / A[r * n + r];
    }
    return true;
}

// Hill tail index estimator on |E - median|
static double hill_index(const std::vector<double>& vals) {
    if (vals.size() < 200) return 0.0;
    std::vector<double> s = vals;
    std::nth_element(s.begin(), s.begin() + s.size() / 2, s.end());
    double med = s[s.size() / 2];
    std::vector<double> dev(vals.size());
    for (size_t i = 0; i < vals.size(); ++i) dev[i] = std::abs(vals[i] - med);
    std::sort(dev.begin(), dev.end(), std::greater<double>());
    size_t k = std::max<size_t>(50, vals.size() / 20); // top 5%
    if (k >= dev.size() || dev[k] <= 1e-15) return 99.0;
    double sum_log = 0.0;
    for (size_t i = 0; i < k; ++i) sum_log += std::log(dev[i] / dev[k]);
    return (sum_log > 1e-15) ? (double(k) / sum_log) : 99.0;
}

int main(int argc, char** argv) {
    std::string mode = "train";
    std::string params_in = "";
    std::string params_out = "params.txt";
    std::string dump_out = "check_dump.txt";
    uint64_t seed = 42;
    int steps = 80;
    int nsamples = 4000;
    int burn = 100;
    int thin = 2;
    double lr = 0.05;
    double diag_shift = 0.02;
    double alpha = -0.02;
    bool use_exp = false;
    double E_shift = -578.0;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--mode" && i + 1 < argc) mode = argv[++i];
        else if (a == "--in" && i + 1 < argc) params_in = argv[++i];
        else if (a == "--out" && i + 1 < argc) params_out = argv[++i];
        else if (a == "--dump" && i + 1 < argc) dump_out = argv[++i];
        else if (a == "--seed" && i + 1 < argc) seed = std::stoull(argv[++i]);
        else if (a == "--steps" && i + 1 < argc) steps = std::stoi(argv[++i]);
        else if (a == "--samples" && i + 1 < argc) nsamples = std::stoi(argv[++i]);
        else if (a == "--burn" && i + 1 < argc) burn = std::stoi(argv[++i]);
        else if (a == "--thin" && i + 1 < argc) thin = std::stoi(argv[++i]);
        else if (a == "--lr" && i + 1 < argc) lr = std::stod(argv[++i]);
        else if (a == "--shift" && i + 1 < argc) diag_shift = std::stod(argv[++i]);
        else if (a == "--alpha" && i + 1 < argc) alpha = std::stod(argv[++i]);
        else if (a == "--eshift" && i + 1 < argc) E_shift = std::stod(argv[++i]);
        else if (a == "--exp" && i + 1 < argc) use_exp = (std::stoi(argv[++i]) != 0);
    }

    Params P;
    if (!params_in.empty()) {
        if (!P.load(params_in)) {
            std::cerr << "Failed to load params from " << params_in << "\n";
            return 1;
        }
    }

    std::mt19937_64 rng(seed);
    Walker w;
    w.init_random_paired(rng, P);

    if (mode == "dump_check") {
        int as = 0, ps = 0, ap = 0, pp = 0;
        for (int b = 0; b < 30; ++b) metropolis_sweep_host(w, P, rng, as, ps, ap, pp);
        w.rebuild(P);
        std::ofstream out(dump_out);
        out << std::setprecision(17);
        for (int s = 0; s < nsamples; ++s) {
            metropolis_sweep_host(w, P, rng, as, ps, ap, pp);
            w.rebuild(P);
            double E0 = 0.0;
            double E1 = w.local_energy_lanczos(P, alpha, E_shift, use_exp, E0);
            int csign = w.canonical_sign();
            double logabs0 = w.logabsdet + w.J_val;
            double f0 = use_exp ? std::exp(alpha * (E0 - E_shift)) : (1.0 + alpha * (E0 - E_shift));
            double logabs1 = logabs0 + std::log(std::abs(f0));
            int csign1 = (f0 >= 0.0) ? csign : -csign;
            // Write occupied dn sites (0..143) then up sites (0..143)
            for (int i = 0; i < NS; ++i) out << (w.occ_dn[i] >= 0 ? 1 : 0);
            out << " ";
            for (int i = 0; i < NS; ++i) out << (w.occ_up[i] >= 0 ? 1 : 0);
            out << " " << logabs0 << " " << csign << " " << E0
                << " " << logabs1 << " " << csign1 << " " << E1 << "\n";
        }
        std::cout << "Wrote " << nsamples << " check configs to " << dump_out << "\n";
        return 0;
    }

    if (mode == "train") {
        std::vector<double> theta;
        P.to_vec(theta);
        double best_E = 1e9;
        std::vector<double> best_theta = theta;

        for (int st = 0; st < steps; ++st) {
            int as = 0, ps = 0, ap = 0, pp = 0;
            int nb = (st == 0) ? burn : 25;
            for (int b = 0; b < nb; ++b) metropolis_sweep_host(w, P, rng, as, ps, ap, pp);
            w.rebuild(P);

            std::vector<double> O_mean(NPARAM, 0.0);
            std::vector<double> EO_mean(NPARAM, 0.0);
            std::vector<double> OO_mean(NPARAM * NPARAM, 0.0);
            std::vector<double> Os(nsamples * NPARAM);
            std::vector<double> Es(nsamples);

            double E_sum = 0.0, E2_sum = 0.0;
            for (int s = 0; s < nsamples; ++s) {
                for (int t = 0; t < thin; ++t) metropolis_sweep_host(w, P, rng, as, ps, ap, pp);
                if (s % 40 == 0) w.rebuild(P);
                double E = w.local_energy_host(P);
                Es[s] = E;
                E_sum += E;
                E2_sum += E * E;
                double* O = &Os[s * NPARAM];
                w.grad_log_psi(O);
                for (int k = 0; k < NPARAM; ++k) {
                    O_mean[k] += O[k];
                    EO_mean[k] += E * O[k];
                }
            }
            double invN = 1.0 / double(nsamples);
            double E_mean = E_sum * invN;
            double E_var = std::max(0.0, E2_sum * invN - E_mean * E_mean);
            double E_se = std::sqrt(E_var * invN);
            for (int k = 0; k < NPARAM; ++k) {
                O_mean[k] *= invN;
                EO_mean[k] *= invN;
            }
            // Build S_ij = <O_i O_j> - <O_i><O_j> and f_i = -(<E O_i> - <E><O_i>)
            std::vector<double> S(NPARAM * NPARAM, 0.0);
            std::vector<double> F(NPARAM, 0.0);
            for (int k = 0; k < NPARAM; ++k) F[k] = -(EO_mean[k] - E_mean * O_mean[k]);
            for (int s = 0; s < nsamples; ++s) {
                const double* O = &Os[s * NPARAM];
                double dO[NPARAM];
                for (int k = 0; k < NPARAM; ++k) dO[k] = O[k] - O_mean[k];
                for (int i = 0; i < NPARAM; ++i) {
                    double di = dO[i];
                    double* Si = &S[i * NPARAM];
                    for (int j = i; j < NPARAM; ++j) Si[j] += di * dO[j];
                }
            }
            for (int i = 0; i < NPARAM; ++i) {
                for (int j = i; j < NPARAM; ++j) {
                    S[i * NPARAM + j] *= invN;
                    S[j * NPARAM + i] = S[i * NPARAM + j];
                }
                S[i * NPARAM + i] += diag_shift;
            }
            std::vector<double> dtheta;
            if (!solve_linear(S, F, dtheta, NPARAM)) {
                std::cerr << "SR solve failed at step " << st << "\n";
                break;
            }
            // Clip step norm for stability
            double nrm = 0.0;
            for (int k = 0; k < NPARAM; ++k) nrm += dtheta[k] * dtheta[k];
            nrm = std::sqrt(nrm);
            double cur_lr = lr;
            if (cur_lr * nrm > 0.25) cur_lr = 0.25 / nrm;
            for (int k = 0; k < NPARAM; ++k) theta[k] += cur_lr * dtheta[k];
            P.from_vec(theta);
            if (!w.rebuild(P)) {
                // Roll back if singular
                for (int k = 0; k < NPARAM; ++k) theta[k] -= cur_lr * dtheta[k];
                P.from_vec(theta);
                w.rebuild(P);
            }
            if (E_mean < best_E) {
                best_E = E_mean;
                best_theta = theta;
                P.save(params_out);
            }
            if (st % 5 == 0 || st == steps - 1) {
                std::cout << "step=" << st
                          << " E/site=" << std::fixed << std::setprecision(6) << (E_mean / NS)
                          << " SE=" << (E_se / NS)
                          << " var/N=" << std::setprecision(4) << (E_var / NS)
                          << " accS=" << std::setprecision(3) << (ps ? double(as) / ps : 0.0)
                          << " accP=" << (pp ? double(ap) / pp : 0.0)
                          << " |dth|=" << (cur_lr * nrm) << std::endl;
            }
        }
        P.from_vec(best_theta);
        P.save(params_out);
        std::cout << "Saved best params (E/site=" << std::fixed << std::setprecision(6)
                  << (best_E / NS) << ") to " << params_out << "\n";
        return 0;
    }

    if (mode == "eval_host") {
        int as = 0, ps = 0, ap = 0, pp = 0;
        for (int b = 0; b < burn; ++b) metropolis_sweep_host(w, P, rng, as, ps, ap, pp);
        w.rebuild(P);
        as = ps = ap = pp = 0;
        std::vector<double> Es(nsamples);
        double sum = 0.0, sum2 = 0.0;
        for (int s = 0; s < nsamples; ++s) {
            for (int t = 0; t < thin; ++t) metropolis_sweep_host(w, P, rng, as, ps, ap, pp);
            if (s % 40 == 0) w.rebuild(P);
            double E = w.local_energy_host(P);
            Es[s] = E;
            sum += E;
            sum2 += E * E;
        }
        double mean = sum / nsamples;
        // Block SE (32 blocks)
        int nb = 32;
        int bsz = nsamples / nb;
        double bvar = 0.0;
        for (int b = 0; b < nb; ++b) {
            double bm = 0.0;
            for (int i = 0; i < bsz; ++i) bm += Es[b * bsz + i];
            bm /= bsz;
            bvar += (bm - mean) * (bm - mean);
        }
        double se = std::sqrt(bvar / (nb * (nb - 1)));
        double var = std::max(0.0, sum2 / nsamples - mean * mean);
        double hill = hill_index(Es);
        std::cout << std::fixed << std::setprecision(6)
                  << "HOST seed=" << seed << " N=" << nsamples
                  << " E/site=" << (mean / NS) << " SE=" << (se / NS)
                  << " E_tot=" << mean << " var/N=" << (var / NS)
                  << " Hill=" << std::setprecision(2) << hill
                  << " accS=" << std::setprecision(3) << (ps ? double(as) / ps : 0.0)
                  << " accP=" << (pp ? double(ap) / pp : 0.0) << std::endl;
        return 0;
    }

    if (mode == "opt_alpha") {
        // Estimate optimal 1-step Lanczos alpha via exact reweighting on host samples
        // For psi_1(x) = psi_0(x) * (1 + alpha * (E0(x) - E_shift)),
        // we compute E0(x) and H2_loc(x) = (H^2 psi_0)(x) / psi_0(x) = sum_{x'} <x|H|x'> (psi_0(x')/psi_0(x)) E0(x')
        // Then <psi_1|H|psi_1> / <psi_1|psi_1> can be evaluated for ANY alpha simultaneously!
        int as = 0, ps = 0, ap = 0, pp = 0;
        for (int b = 0; b < burn; ++b) metropolis_sweep_host(w, P, rng, as, ps, ap, pp);
        w.rebuild(P);
        std::vector<double> dE(nsamples), dH2(nsamples);
        double meanE0 = 0.0;
        std::vector<double> rawE0(nsamples), rawH2(nsamples);
        for (int s = 0; s < nsamples; ++s) {
            for (int t = 0; t < thin; ++t) metropolis_sweep_host(w, P, rng, as, ps, ap, pp);
            if (s % 20 == 0) w.rebuild(P);
            double E0 = w.local_energy_host(P);
            rawE0[s] = E0;
            meanE0 += E0;
            // Compute H2_loc(x) = U*Nd*E0 + sum_hop (-t) * ratio * E0(x')
            double H2 = (U_INT * w.n_doublon) * E0;
            Walker tmp;
            for (int ku = 0; ku < NE; ++ku) {
                int a = w.r_up[ku];
                for (int dir = 0; dir < 4; ++dir) {
                    int b = LAT.nbr[a][dir];
                    if (w.occ_up[b] >= 0) continue;
                    double rdet = w.det_ratio_up(P, ku, b);
                    if (std::abs(rdet) < 1e-13) continue;
                    double dJ = w.delta_J_hop(P, true, a, b);
                    tmp = w;
                    tmp.apply_hop(P, true, ku, a, b, rdet, dJ);
                    H2 -= T_HOP * rdet * std::exp(dJ) * tmp.local_energy_host(P);
                }
            }
            for (int kd = 0; kd < NE; ++kd) {
                int a = w.r_dn[kd];
                for (int dir = 0; dir < 4; ++dir) {
                    int b = LAT.nbr[a][dir];
                    if (w.occ_dn[b] >= 0) continue;
                    double rdet = w.det_ratio_dn(P, kd, b);
                    if (std::abs(rdet) < 1e-13) continue;
                    double dJ = w.delta_J_hop(P, false, a, b);
                    tmp = w;
                    tmp.apply_hop(P, false, kd, a, b, rdet, dJ);
                    H2 -= T_HOP * rdet * std::exp(dJ) * tmp.local_energy_host(P);
                }
            }
            rawH2[s] = H2;
        }
        meanE0 /= nsamples;
        std::cout << "Host mean E0/site=" << std::fixed << std::setprecision(6) << (meanE0 / NS)
                  << " (E_shift=" << meanE0 << ")\n";
        // For shifted operator dH = H - meanE0:
        // dE[s] = E0 - meanE0, dH2[s] = (dH^2 psi0)/psi0 = H2 - 2*meanE0*E0 + meanE0^2
        // Wait: <psi_1|dH|psi_1> / <psi_1|psi_1>
        // Numerator = < (1 + a dE) * (dE + a dH2) > = <dE> + a (<dE^2> + <dH2>) + a^2 <dE * dH2>
        // Denom     = < (1 + a dE)^2 > = 1 + 2 a <dE> + a^2 <dE^2>
        double m1 = 0, m2 = 0, m3 = 0;
        for (int s = 0; s < nsamples; ++s) {
            double e = rawE0[s] - meanE0;
            double h2 = rawH2[s] - 2.0 * meanE0 * rawE0[s] + meanE0 * meanE0;
            m1 += e;
            m2 += e * e;
            m3 += e * h2; // note <e*h2> = <dH^3>
        }
        m1 /= nsamples; m2 /= nsamples; m3 /= nsamples;
        double best_a = 0.0, best_e1 = meanE0;
        for (double a = -0.40; a <= 0.0; a += 0.005) {
            double num = 0.0, den = 0.0;
            for (int s = 0; s < nsamples; ++s) {
                double e = rawE0[s] - meanE0;
                double h2 = rawH2[s] - 2.0 * meanE0 * rawE0[s] + meanE0 * meanE0;
                double f = 1.0 + a * e;
                num += f * (e + a * h2);
                den += f * f;
            }
            double e1 = meanE0 + num / den;
            if (e1 < best_e1) { best_e1 = e1; best_a = a; }
        }
        std::cout << "Linear Lanczos scan (N=" << nsamples << "): best_alpha=" << std::setprecision(4) << best_a
                  << " E_shift=" << std::setprecision(4) << meanE0
                  << " reweighted E1/site=" << std::setprecision(6) << (best_e1 / NS)
                  << " gain=" << ((meanE0 - best_e1) / NS) << std::endl;
        for (double a : {-0.05, -0.10, -0.15, -0.20, -0.25, -0.30}) {
            double num = 0.0, den = 0.0;
            for (int s = 0; s < nsamples; ++s) {
                double e = rawE0[s] - meanE0;
                double h2 = rawH2[s] - 2.0 * meanE0 * rawE0[s] + meanE0 * meanE0;
                double f = 1.0 + a * e;
                num += f * (e + a * h2);
                den += f * f;
            }
            std::cout << "  alpha=" << std::setprecision(3) << a << " -> E1/site=" << std::setprecision(6) << ((meanE0 + num / den) / NS) << std::endl;
        }
        return 0;
    }

    if (mode == "eval_lanczos") {
        // Direct Metropolis sampling of |psi_1(x)|^2
        int as = 0, ps = 0, ap = 0, pp = 0;
        // Warm up host first
        for (int b = 0; b < burn; ++b) metropolis_sweep_host(w, P, rng, as, ps, ap, pp);
        w.rebuild(P);
        double cur_E0 = w.local_energy_host(P);
        int acc = 0, prop = 0;
        for (int b = 0; b < 30; ++b) metropolis_sweep_lanczos(w, P, alpha, E_shift, use_exp, cur_E0, rng, acc, prop);
        w.rebuild(P);
        cur_E0 = w.local_energy_host(P);
        acc = prop = 0;
        std::vector<double> Es(nsamples);
        double sum = 0.0, sum2 = 0.0;
        double min_abs_f = 1e9;
        for (int s = 0; s < nsamples; ++s) {
            for (int t = 0; t < thin; ++t) metropolis_sweep_lanczos(w, P, alpha, E_shift, use_exp, cur_E0, rng, acc, prop);
            if (s % 20 == 0) {
                w.rebuild(P);
                cur_E0 = w.local_energy_host(P);
            }
            double E0_chk = 0.0;
            double E1 = w.local_energy_lanczos(P, alpha, E_shift, use_exp, E0_chk);
            cur_E0 = E0_chk;
            double f0 = use_exp ? std::exp(alpha * (E0_chk - E_shift)) : std::abs(1.0 + alpha * (E0_chk - E_shift));
            if (f0 < min_abs_f) min_abs_f = f0;
            Es[s] = E1;
            sum += E1;
            sum2 += E1 * E1;
        }
        double mean = sum / nsamples;
        int nb = 32;
        int bsz = std::max(1, nsamples / nb);
        nb = nsamples / bsz;
        double bvar = 0.0;
        for (int b = 0; b < nb; ++b) {
            double bm = 0.0;
            for (int i = 0; i < bsz; ++i) bm += Es[b * bsz + i];
            bm /= bsz;
            bvar += (bm - mean) * (bm - mean);
        }
        double se = (nb > 1) ? std::sqrt(bvar / (nb * (nb - 1))) : 0.0;
        double var = std::max(0.0, sum2 / nsamples - mean * mean);
        double hill = hill_index(Es);
        std::cout << std::fixed << std::setprecision(6)
                  << "LANCZOS seed=" << seed << " N=" << nsamples
                  << " alpha=" << std::setprecision(4) << alpha
                  << " E/site=" << std::setprecision(6) << (mean / NS)
                  << " SE=" << (se / NS)
                  << " E_tot=" << mean << " var/N=" << std::setprecision(4) << (var / NS)
                  << " Hill=" << std::setprecision(2) << hill
                  << " min|f|=" << std::setprecision(4) << min_abs_f
                  << " acc=" << std::setprecision(3) << (prop ? double(acc) / prop : 0.0) << std::endl;
        return 0;
    }

    std::cerr << "Unknown mode: " << mode << "\n";
    return 1;
}
