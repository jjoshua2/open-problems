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

static constexpr int LX = 12;
static constexpr int LY = 12;
static constexpr int NS = LX * LY; // 144
static constexpr int NE = 63;      // 63 up, 63 dn
static constexpr double T_HOP = 1.0;
static constexpr double U_INT = -8.0;
static constexpr double N_BAR = 2.0 * NE / double(NS); // 0.875
static constexpr int NDIST = 28;
static constexpr int N3B = 18;
static constexpr int NPARAM_BASE = 27 + 1 + 27 * 4; // 136
static constexpr int NPARAM = NPARAM_BASE + N3B;    // 154

struct Lattice {
    int nbr[NS][4];
    int nnn[NS][4];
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
                nnn[i][0] = ((x + 1) % LX) * LY + ((y + 1) % LY);
                nnn[i][1] = ((x + 1) % LX) * LY + ((y + LY - 1) % LY);
                nnn[i][2] = ((x + LX - 1) % LX) * LY + ((y + 1) % LY);
                nnn[i][3] = ((x + LX - 1) % LX) * LY + ((y + LY - 1) % LY);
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
    double c3[N3B];

    Params() {
        std::memset(this, 0, sizeof(Params));
        f_pair[0] = 1.0;
        f_pair[1] = 0.15;
        f_pair[2] = 0.05;
        f_pair[3] = 0.03;
        g_gutz = 0.8;
        v_n[1] = -0.05;
        v_s[1] = -0.15;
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
        for (int k = 0; k < N3B; ++k) out[p++] = c3[k];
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
        for (int k = 0; k < N3B; ++k) c3[k] = (p < int(v.size())) ? v[p++] : 0.0;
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
        std::vector<double> v;
        double x;
        while (f >> x) v.push_back(x);
        if (int(v.size()) != NPARAM_BASE && int(v.size()) != NPARAM) return false;
        from_vec(v);
        return true;
    }
};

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
    int r_up[NE];
    int r_dn[NE];
    int occ_up[NS];
    int occ_dn[NS];
    double W[NE * NE];
    double logabsdet;
    int det_sign;
    double phi_n[NS], phi_s[NS], phi_p[NS], phi_cn[NS], phi_cp[NS];
    // Cached local neighbor sums for 3-body terms
    int D1[NS], H1[NS], P1[NS], S1[NS], D2[NS], H2[NS];
    double J_val;
    int n_doublon;

    inline int site_d(int i) const { return (occ_up[i] >= 0 && occ_dn[i] >= 0) ? 1 : 0; }
    inline int site_h(int i) const { return (occ_up[i] < 0 && occ_dn[i] < 0) ? 1 : 0; }
    inline int site_p(int i) const { return ((occ_up[i] >= 0) != (occ_dn[i] >= 0)) ? 1 : 0; }
    inline int site_s(int i) const { return (occ_up[i] >= 0 ? 1 : 0) - (occ_dn[i] >= 0 ? 1 : 0); }
    inline double site_n(int i) const { return (occ_up[i] >= 0 ? 1.0 : 0.0) + (occ_dn[i] >= 0 ? 1.0 : 0.0); }

    inline double site_3body(const Params& P, int i, int di, int hi, int pi, int si,
                             int d1, int h1, int p1, int s1, int d2, int h2) const {
        double v = 0.0;
        if (di) {
            v += P.c3[0] * (h1 * h1)
               + P.c3[2] * (h1 * h1 * h1)
               + P.c3[4] * (d1 * d1)
               + P.c3[9] * (p1 * p1)
               + P.c3[11] * (h1 * p1)
               + P.c3[16] * (h2 * h2);
        } else if (hi) {
            v += P.c3[1] * (d1 * d1)
               + P.c3[3] * (d1 * d1 * d1)
               + P.c3[5] * (h1 * h1)
               + P.c3[10] * (p1 * p1)
               + P.c3[12] * (d1 * p1)
               + P.c3[17] * (d2 * d2);
        } else { // pi == 1
            v += P.c3[6] * (d1 * d1)
               + P.c3[7] * (h1 * h1)
               + P.c3[8] * (d1 * h1)
               + P.c3[13] * (p1 * p1)
               + P.c3[14] * (si * s1 * d1)
               + P.c3[15] * (si * s1 * h1);
        }
        return v;
    }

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
        int dv[NS], hv[NS], ipv[NS], isv[NS];
        for (int i = 0; i < NS; ++i) {
            nv[i] = site_n(i) - N_BAR;
            sv[i] = double(site_s(i));
            pv[i] = double(site_p(i));
            dv[i] = site_d(i);
            hv[i] = site_h(i);
            ipv[i] = site_p(i);
            isv[i] = site_s(i);
            n_doublon += dv[i];
        }
        double jsum_n = 0.0, jsum_s = 0.0, jsum_p = 0.0, jsum_c = 0.0;
        double j3 = 0.0;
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
            phi_n[i] = fn; phi_s[i] = fs; phi_p[i] = fp;
            phi_cn[i] = fcn; phi_cp[i] = fcp;
            jsum_n += nv[i] * fn;
            jsum_s += sv[i] * fs;
            jsum_p += pv[i] * fp;
            jsum_c += nv[i] * fcn;

            int d1 = 0, h1 = 0, p1 = 0, s1 = 0, d2 = 0, h2 = 0;
            for (int m = 0; m < 4; ++m) {
                int j = LAT.nbr[i][m];
                d1 += dv[j]; h1 += hv[j]; p1 += ipv[j]; s1 += isv[j];
                int k = LAT.nnn[i][m];
                d2 += dv[k]; h2 += hv[k];
            }
            D1[i] = d1; H1[i] = h1; P1[i] = p1; S1[i] = s1; D2[i] = d2; H2[i] = h2;
            j3 += site_3body(P, i, dv[i], hv[i], ipv[i], isv[i], d1, h1, p1, s1, d2, h2);
        }
        J_val = P.g_gutz * n_doublon + 0.5 * (jsum_n + jsum_s + jsum_p) + jsum_c + j3;
        return true;
    }

    inline double delta_J_hop(const Params& P, bool is_up, int a, int b) const {
        double dn_a = -1.0, dn_b = +1.0;
        double ds_a = is_up ? -1.0 : +1.0;
        double ds_b = is_up ? +1.0 : -1.0;
        int other_a = is_up ? (occ_dn[a] >= 0 ? 1 : 0) : (occ_up[a] >= 0 ? 1 : 0);
        int other_b = is_up ? (occ_dn[b] >= 0 ? 1 : 0) : (occ_up[b] >= 0 ? 1 : 0);
        int dd_a = -other_a, dd_b = other_b;
        int dh_a = 1 - other_a, dh_b = -(1 - other_b);
        int dp_a = 2 * other_a - 1, dp_b = 1 - 2 * other_b;
        int ids_a = is_up ? -1 : +1;
        int ids_b = is_up ? +1 : -1;

        int dab = LAT.dist_id[a][b];
        double dJ = P.g_gutz * (dd_a + dd_b);
        dJ += dn_a * phi_n[a] + dn_b * phi_n[b] + P.v_n[dab] * dn_a * dn_b;
        dJ += ds_a * phi_s[a] + ds_b * phi_s[b] + P.v_s[dab] * ds_a * ds_b;
        dJ += dp_a * phi_p[a] + dp_b * phi_p[b] + P.v_p[dab] * dp_a * dp_b;
        dJ += dn_a * phi_cn[a] + dn_b * phi_cn[b] + dp_a * phi_cp[a] + dp_b * phi_cp[b]
              + P.v_c[dab] * (dn_a * dp_b + dn_b * dp_a);

        // 3-body delta: collect unique affected sites (a, b, nbr(a), nbr(b), nnn(a), nnn(b))
        int aff[18];
        int naff = 0;
        auto add_aff = [&](int s) {
            for (int t = 0; t < naff; ++t) if (aff[t] == s) return;
            aff[naff++] = s;
        };
        add_aff(a); add_aff(b);
        for (int m = 0; m < 4; ++m) {
            add_aff(LAT.nbr[a][m]); add_aff(LAT.nbr[b][m]);
            add_aff(LAT.nnn[a][m]); add_aff(LAT.nnn[b][m]);
        }
        for (int t = 0; t < naff; ++t) {
            int i = aff[t];
            int di0 = site_d(i), hi0 = site_h(i), pi0 = site_p(i), si0 = site_s(i);
            double old_v = site_3body(P, i, di0, hi0, pi0, si0, D1[i], H1[i], P1[i], S1[i], D2[i], H2[i]);
            int di1 = di0 + (i == a ? dd_a : 0) + (i == b ? dd_b : 0);
            int hi1 = hi0 + (i == a ? dh_a : 0) + (i == b ? dh_b : 0);
            int pi1 = pi0 + (i == a ? dp_a : 0) + (i == b ? dp_b : 0);
            int si1 = si0 + (i == a ? ids_a : 0) + (i == b ? ids_b : 0);
            int d1 = D1[i], h1 = H1[i], p1 = P1[i], s1 = S1[i], d2 = D2[i], h2 = H2[i];
            int dia = LAT.dist_id[i][a];
            int dib = LAT.dist_id[i][b];
            if (dia == 1) { d1 += dd_a; h1 += dh_a; p1 += dp_a; s1 += ids_a; }
            else if (dia == 2) { d2 += dd_a; h2 += dh_a; }
            if (dib == 1) { d1 += dd_b; h1 += dh_b; p1 += dp_b; s1 += ids_b; }
            else if (dib == 2) { d2 += dd_b; h2 += dh_b; }
            double new_v = site_3body(P, i, di1, hi1, pi1, si1, d1, h1, p1, s1, d2, h2);
            dJ += (new_v - old_v);
        }
        return dJ;
    }

    inline double det_ratio_up(const Params& P, int ku, int b) const {
        double r = 0.0;
        for (int c = 0; c < NE; ++c) r += P.f_pair[LAT.dist_id[b][r_dn[c]]] * W[c * NE + ku];
        return r;
    }

    inline double det_ratio_dn(const Params& P, int kd, int b) const {
        double r = 0.0;
        const double* Wrow = &W[kd * NE];
        for (int row = 0; row < NE; ++row) r += Wrow[row] * P.f_pair[LAT.dist_id[r_up[row]][b]];
        return r;
    }

    void apply_hop(const Params& P, bool is_up, int k, int a, int b, double ratio_det, double dJ) {
        double dn_a = -1.0, dn_b = +1.0;
        double ds_a = is_up ? -1.0 : +1.0;
        double ds_b = is_up ? +1.0 : -1.0;
        int other_a = is_up ? (occ_dn[a] >= 0 ? 1 : 0) : (occ_up[a] >= 0 ? 1 : 0);
        int other_b = is_up ? (occ_dn[b] >= 0 ? 1 : 0) : (occ_up[b] >= 0 ? 1 : 0);
        int dd_a = -other_a, dd_b = other_b;
        int dh_a = 1 - other_a, dh_b = -(1 - other_b);
        int dp_a = 2 * other_a - 1, dp_b = 1 - 2 * other_b;
        int ids_a = is_up ? -1 : +1;
        int ids_b = is_up ? +1 : -1;

        if (is_up) {
            double inv_r = 1.0 / ratio_det;
            double u[NE], fnew[NE];
            for (int c = 0; c < NE; ++c) fnew[c] = P.f_pair[LAT.dist_id[b][r_dn[c]]];
            for (int j = 0; j < NE; ++j) {
                double s = 0.0;
                for (int c = 0; c < NE; ++c) s += fnew[c] * W[c * NE + j];
                u[j] = (j == k) ? (s - 1.0) * inv_r : s * inv_r;
            }
            for (int c = 0; c < NE; ++c) {
                double wck = W[c * NE + k];
                double* Wrow = &W[c * NE];
                for (int j = 0; j < NE; ++j) Wrow[j] -= wck * u[j];
            }
            occ_up[a] = -1; occ_up[b] = k; r_up[k] = b;
        } else {
            double inv_r = 1.0 / ratio_det;
            double v[NE], fnew[NE];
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
                for (int j = 0; j < NE; ++j) Wrow[j] -= vi * Wk[j];
            }
            occ_dn[a] = -1; occ_dn[b] = k; r_dn[k] = b;
        }

        if (ratio_det < 0.0) det_sign = -det_sign;
        logabsdet += std::log(std::abs(ratio_det));
        n_doublon += (dd_a + dd_b);
        J_val += dJ;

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
        for (int m = 0; m < 4; ++m) {
            int ja = LAT.nbr[a][m], jb = LAT.nbr[b][m];
            D1[ja] += dd_a; H1[ja] += dh_a; P1[ja] += dp_a; S1[ja] += ids_a;
            D1[jb] += dd_b; H1[jb] += dh_b; P1[jb] += dp_b; S1[jb] += ids_b;
            int ka = LAT.nnn[a][m], kb = LAT.nnn[b][m];
            D2[ka] += dd_a; H2[ka] += dh_a;
            D2[kb] += dd_b; H2[kb] += dh_b;
        }
    }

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

    static inline double eval_factor(double E0, double alpha, double beta, double E_shift, double cap, int ftype) {
        double dE = E0 - E_shift;
        if (ftype == 0) return 1.0 + alpha * dE;
        if (ftype == 1) return std::exp(alpha * cap * std::tanh(dE / cap));
        return 1.0 + alpha * dE + beta * dE * dE;
    }

    double local_energy_lanczos(const Params& P, double alpha, double beta, double E_shift, double cap, int ftype, double& eloc0_out) const {
        double E0 = local_energy_host(P);
        eloc0_out = E0;
        double f0 = eval_factor(E0, alpha, beta, E_shift, cap, ftype);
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
                double fp = eval_factor(E0_p, alpha, beta, E_shift, cap, ftype);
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
                double fp = eval_factor(E0_p, alpha, beta, E_shift, cap, ftype);
                E1 -= T_HOP * rdet * std::exp(dJ) * (fp / f0);
            }
        }
        return E1;
    }

    void grad_log_psi(double* O) const {
        std::memset(O, 0, sizeof(double) * NPARAM);
        for (int r = 0; r < NE; ++r) {
            int su = r_up[r];
            for (int c = 0; c < NE; ++c) {
                int d = LAT.dist_id[su][r_dn[c]];
                if (d > 0) O[d - 1] += W[c * NE + r];
            }
        }
        O[27] = double(n_doublon);
        double nv[NS], sv[NS], pv[NS];
        for (int i = 0; i < NS; ++i) {
            nv[i] = site_n(i) - N_BAR;
            sv[i] = double(site_s(i));
            pv[i] = double(site_p(i));
        }
        for (int i = 0; i < NS; ++i) {
            for (int j = i + 1; j < NS; ++j) {
                int d = LAT.dist_id[i][j];
                O[28 + (d - 1)] += nv[i] * nv[j];
                O[55 + (d - 1)] += sv[i] * sv[j];
                O[82 + (d - 1)] += pv[i] * pv[j];
                O[109 + (d - 1)] += nv[i] * pv[j] + nv[j] * pv[i];
            }
            int di = site_d(i), hi = site_h(i), si = site_s(i);
            int d1 = D1[i], h1 = H1[i], p1 = P1[i], s1 = S1[i], d2 = D2[i], h2 = H2[i];
            if (di) {
                O[NPARAM_BASE + 0] += h1 * h1;
                O[NPARAM_BASE + 2] += h1 * h1 * h1;
                O[NPARAM_BASE + 4] += d1 * d1;
                O[NPARAM_BASE + 9] += p1 * p1;
                O[NPARAM_BASE + 11] += h1 * p1;
                O[NPARAM_BASE + 16] += h2 * h2;
            } else if (hi) {
                O[NPARAM_BASE + 1] += d1 * d1;
                O[NPARAM_BASE + 3] += d1 * d1 * d1;
                O[NPARAM_BASE + 5] += h1 * h1;
                O[NPARAM_BASE + 10] += p1 * p1;
                O[NPARAM_BASE + 12] += d1 * p1;
                O[NPARAM_BASE + 17] += d2 * d2;
            } else {
                O[NPARAM_BASE + 6] += d1 * d1;
                O[NPARAM_BASE + 7] += h1 * h1;
                O[NPARAM_BASE + 8] += d1 * h1;
                O[NPARAM_BASE + 13] += p1 * p1;
                O[NPARAM_BASE + 14] += si * s1 * d1;
                O[NPARAM_BASE + 15] += si * s1 * h1;
            }
        }
    }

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
            for (int k = 0; k < NE; ++k) {
                r_up[k] = sites[k]; occ_up[sites[k]] = k;
                int sdn = (k < NE - 3) ? sites[k] : sites[k + 3];
                r_dn[k] = sdn; occ_dn[sdn] = k;
            }
            if (rebuild(P)) return;
        }
        std::cerr << "Failed to initialize nonsingular walker!\n";
        std::exit(1);
    }
};

static void metropolis_sweep_host(Walker& w, const Params& P, std::mt19937_64& rng,
                                  int& acc_single, int& prop_single,
                                  int& acc_pair, int& prop_pair) {
    std::uniform_real_distribution<double> U01(0.0, 1.0);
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
    for (int step = 0; step < NE / 2; ++step) {
        int ku = int(rng() % NE);
        int a = w.r_up[ku];
        int kd = w.occ_dn[a];
        if (kd < 0) continue;
        int b = (rng() & 1) ? LAT.nbr[a][rng() & 3] : int(rng() % NS);
        if (w.occ_up[b] >= 0 || w.occ_dn[b] >= 0) continue;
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

static void metropolis_sweep_lanczos(Walker& w, const Params& P, double alpha, double beta,
                                     double E_shift, double cap, int ftype,
                                     double& cur_E0, std::mt19937_64& rng,
                                     int& acc, int& prop) {
    std::uniform_real_distribution<double> U01(0.0, 1.0);
    for (int step = 0; step < 36; ++step) {
        if (step % 3 != 0) {
            bool is_up = (rng() & 1);
            int k = int(rng() % NE);
            int a = is_up ? w.r_up[k] : w.r_dn[k];
            int b = LAT.nbr[a][rng() & 3];
            if ((is_up ? w.occ_up[b] : w.occ_dn[b]) >= 0) continue;
            prop++;
            double rdet = is_up ? w.det_ratio_up(P, k, b) : w.det_ratio_dn(P, k, b);
            if (std::abs(rdet) < 1e-13) continue;
            double dJ = w.delta_J_hop(P, is_up, a, b);
            Walker tmp = w;
            tmp.apply_hop(P, is_up, k, a, b, rdet, dJ);
            double E0_p = tmp.local_energy_host(P);
            double f0 = Walker::eval_factor(cur_E0, alpha, beta, E_shift, cap, ftype);
            double fp = Walker::eval_factor(E0_p, alpha, beta, E_shift, cap, ftype);
            if (std::abs(fp) < 1e-13 || !std::isfinite(fp)) continue;
            double log_prob = 2.0 * (std::log(std::abs(rdet)) + dJ + std::log(std::abs(fp / f0)));
            if (log_prob >= 0.0 || std::log(U01(rng)) < log_prob) {
                w = tmp;
                cur_E0 = E0_p;
                acc++;
            }
        } else {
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
            double f0 = Walker::eval_factor(cur_E0, alpha, beta, E_shift, cap, ftype);
            double fp = Walker::eval_factor(E0_p, alpha, beta, E_shift, cap, ftype);
            if (std::abs(fp) < 1e-13 || !std::isfinite(fp)) continue;
            double log_prob = 2.0 * (std::log(std::abs(r1 * r2)) + dJ1 + dJ2 + std::log(std::abs(fp / f0)));
            if (log_prob >= 0.0 || std::log(U01(rng)) < log_prob) {
                w = tmp;
                cur_E0 = E0_p;
                acc++;
            }
        }
    }
}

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

static double hill_index(const std::vector<double>& vals) {
    if (vals.size() < 200) return 0.0;
    std::vector<double> s = vals;
    std::nth_element(s.begin(), s.begin() + s.size() / 2, s.end());
    double med = s[s.size() / 2];
    std::vector<double> dev(vals.size());
    for (size_t i = 0; i < vals.size(); ++i) dev[i] = std::abs(vals[i] - med);
    std::sort(dev.begin(), dev.end(), std::greater<double>());
    size_t k = std::max<size_t>(50, vals.size() / 20);
    if (k >= dev.size() || dev[k] <= 1e-15) return 99.0;
    double sum_log = 0.0;
    for (size_t i = 0; i < k; ++i) sum_log += std::log(dev[i] / dev[k]);
    return (sum_log > 1e-15) ? (double(k) / sum_log) : 99.0;
}

int main(int argc, char** argv) {
    std::string mode = "train";
    std::string params_in = "";
    std::string params_out = "params_v2.txt";
    std::string dump_out = "check_dump_v2.txt";
    uint64_t seed = 42;
    int steps = 60;
    int nsamples = 4000;
    int burn = 100;
    int thin = 1;
    double lr = 0.03;
    double diag_shift = 0.03;
    double alpha = -0.11;
    double beta = 0.0;
    double E_shift = -577.7;
    double cap = 15.0;
    int ftype = 0; // 0=linear, 1=bounded_exp, 2=quadratic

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
        else if (a == "--beta" && i + 1 < argc) beta = std::stod(argv[++i]);
        else if (a == "--eshift" && i + 1 < argc) E_shift = std::stod(argv[++i]);
        else if (a == "--cap" && i + 1 < argc) cap = std::stod(argv[++i]);
        else if (a == "--ftype" && i + 1 < argc) ftype = std::stoi(argv[++i]);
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
        for (int b = 0; b < 40; ++b) metropolis_sweep_host(w, P, rng, as, ps, ap, pp);
        w.rebuild(P);
        std::ofstream out(dump_out);
        out << std::setprecision(17);
        for (int s = 0; s < nsamples; ++s) {
            metropolis_sweep_host(w, P, rng, as, ps, ap, pp);
            w.rebuild(P);
            double E0 = 0.0;
            double E1 = w.local_energy_lanczos(P, alpha, beta, E_shift, cap, ftype, E0);
            int csign = w.canonical_sign();
            double logabs0 = w.logabsdet + w.J_val;
            double f0 = Walker::eval_factor(E0, alpha, beta, E_shift, cap, ftype);
            double logabs1 = logabs0 + std::log(std::abs(f0));
            int csign1 = (f0 >= 0.0) ? csign : -csign;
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

            std::vector<double> O_mean(NPARAM, 0.0), EO_mean(NPARAM, 0.0);
            std::vector<double> Os(nsamples * NPARAM);
            double E_sum = 0.0, E2_sum = 0.0;
            for (int s = 0; s < nsamples; ++s) {
                for (int t = 0; t < thin; ++t) metropolis_sweep_host(w, P, rng, as, ps, ap, pp);
                if (s % 40 == 0) w.rebuild(P);
                double E = w.local_energy_host(P);
                E_sum += E; E2_sum += E * E;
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
            for (int k = 0; k < NPARAM; ++k) { O_mean[k] *= invN; EO_mean[k] *= invN; }

            std::vector<double> S(NPARAM * NPARAM, 0.0), F(NPARAM, 0.0);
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
            double nrm = 0.0;
            for (int k = 0; k < NPARAM; ++k) nrm += dtheta[k] * dtheta[k];
            nrm = std::sqrt(nrm);
            double cur_lr = lr;
            if (cur_lr * nrm > 0.15) cur_lr = 0.15 / nrm;
            for (int k = 0; k < NPARAM; ++k) theta[k] += cur_lr * dtheta[k];
            P.from_vec(theta);
            if (!w.rebuild(P)) {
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
            Es[s] = E; sum += E; sum2 += E * E;
        }
        double mean = sum / nsamples;
        int nb = 32, bsz = nsamples / nb;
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
                  << "HOST_V2 seed=" << seed << " N=" << nsamples
                  << " E/site=" << (mean / NS) << " SE=" << (se / NS)
                  << " E_tot=" << mean << " var/N=" << std::setprecision(4) << (var / NS)
                  << " Hill=" << std::setprecision(2) << hill
                  << " accS=" << std::setprecision(3) << (ps ? double(as) / ps : 0.0)
                  << " accP=" << (pp ? double(ap) / pp : 0.0) << std::endl;
        return 0;
    }

    if (mode == "eval_lanczos") {
        int as = 0, ps = 0, ap = 0, pp = 0;
        for (int b = 0; b < burn; ++b) metropolis_sweep_host(w, P, rng, as, ps, ap, pp);
        w.rebuild(P);
        double cur_E0 = w.local_energy_host(P);
        int acc = 0, prop = 0;
        for (int b = 0; b < 40; ++b) metropolis_sweep_lanczos(w, P, alpha, beta, E_shift, cap, ftype, cur_E0, rng, acc, prop);
        w.rebuild(P);
        cur_E0 = w.local_energy_host(P);
        acc = prop = 0;
        std::vector<double> Es(nsamples);
        double sum = 0.0, sum2 = 0.0;
        double min_abs_f = 1e9;
        for (int s = 0; s < nsamples; ++s) {
            for (int t = 0; t < thin; ++t) metropolis_sweep_lanczos(w, P, alpha, beta, E_shift, cap, ftype, cur_E0, rng, acc, prop);
            if (s % 20 == 0) {
                w.rebuild(P);
                cur_E0 = w.local_energy_host(P);
            }
            double E0_chk = 0.0;
            double E1 = w.local_energy_lanczos(P, alpha, beta, E_shift, cap, ftype, E0_chk);
            cur_E0 = E0_chk;
            double f0 = std::abs(Walker::eval_factor(E0_chk, alpha, beta, E_shift, cap, ftype));
            if (f0 < min_abs_f) min_abs_f = f0;
            Es[s] = E1; sum += E1; sum2 += E1 * E1;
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
                  << "LANCZOS_V2 ftype=" << ftype << " seed=" << seed << " N=" << nsamples
                  << " alpha=" << std::setprecision(4) << alpha << " beta=" << beta
                  << " E/site=" << std::setprecision(6) << (mean / NS)
                  << " SE=" << (se / NS)
                  << " E_tot=" << mean << " var/N=" << std::setprecision(4) << (var / NS)
                  << " Hill=" << std::setprecision(2) << hill
                  << " min|f|=" << std::setprecision(4) << min_abs_f
                  << " acc=" << std::setprecision(3) << (prop ? double(acc) / prop : 0.0) << std::endl;
        return 0;
    }

    return 1;
}
