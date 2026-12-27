// t-J variational Monte Carlo engine (CPU). Configurations: site code 0 hole, 1 up, 2 down.
// Verifier input order: x[i] = down occupation of site i, x[N+i] = up occupation (i < N).
// Sign convention: Jordan-Wigner with down orbitals 0..N-1 then up orbitals N..2N-1 (NetKet order).
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>
#include <random>
using std::vector;

static int N = 0, NU = 0, ND = 0, MODE = 0;   // MODE 0: up x down Slater; 1: pair det F[up, dn]
static double JJ = 0.4;
static vector<int> BI, BJ;                     // bonds
static vector<vector<int>> NBR;                // neighbours
static vector<double> OU, OD;                  // Slater orbitals (N x NU, N x ND) row = site
static vector<double> F;                       // pair matrix N x N
static vector<double> VHH, VSS, VHS;            // pair Jastrow N x N (symmetric, zero diag)
static vector<double> V3;                      // triplet density terms: sum_{j<k in nbr(i)} v3[i*N*N + j*N + k] q_j q_k, q = 1 - 2 n_hole? use charges
static double C1 = 0, C2 = 0, ESHIFT = 0, LDAMP = 0; // Lanczos polynomial factor
static int NPAR_UNUSED = 0;

// ---------- LU log|det| ----------
static double logdet_sign(double *A, int n, int &sign) {
    double la = 0.0; sign = 1;
    for (int c = 0; c < n; ++c) {
        int p = c;
        for (int r = c + 1; r < n; ++r) if (std::fabs(A[r * n + c]) > std::fabs(A[p * n + c])) p = r;
        if (A[p * n + c] == 0.0) { sign = 0; return -INFINITY; }
        if (p != c) { for (int k = 0; k < n; ++k) std::swap(A[p * n + k], A[c * n + k]); sign = -sign; }
        double d = A[c * n + c];
        if (d < 0) sign = -sign;
        la += std::log(std::fabs(d));
        for (int r = c + 1; r < n; ++r) {
            double m = A[r * n + c] / d;
            for (int k = c + 1; k < n; ++k) A[r * n + k] -= m * A[c * n + k];
        }
    }
    return la;
}

struct Conf {
    vector<int8_t> s;  // site codes
};

static thread_local vector<double> BUF;

// bare log amplitude (determinant part + jastrow), returns -inf if zero; sign via im
static void bare_log(const int8_t *s, double &lr, double &sgn) {
    double jas = 0.0;
    for (int i = 0; i < N; ++i) {
        for (int j = i + 1; j < N; ++j) {
            int hi = s[i] == 0, hj = s[j] == 0;
            jas += VHH[i * N + j] * hi * hj;
            if (s[i] && s[j]) {
                double zi = s[i] == 1 ? 0.5 : -0.5, zj = s[j] == 1 ? 0.5 : -0.5;
                jas += VSS[i * N + j] * zi * zj;
            }
            // hole-spin: hole at i, spin at j and vice versa
            if (hi && s[j]) jas += VHS[i * N + j] * (s[j] == 1 ? 0.5 : -0.5);
            if (hj && s[i]) jas += VHS[j * N + i] * (s[i] == 1 ? 0.5 : -0.5);
        }
    }
    int sign = 1;
    double ld;
    if (MODE == 0) {
        BUF.resize(std::max(NU, ND) * std::max(NU, ND) + 1);
        int r = 0;
        for (int i = 0; i < N; ++i) if (s[i] == 1) { for (int k = 0; k < NU; ++k) BUF[r * NU + k] = OU[i * NU + k]; r++; }
        if (r != NU) { lr = -INFINITY; sgn = 0; return; }
        int s1; ld = logdet_sign(BUF.data(), NU, s1);
        r = 0;
        vector<double> B2(ND * ND + 1);
        for (int i = 0; i < N; ++i) if (s[i] == 2) { for (int k = 0; k < ND; ++k) B2[r * ND + k] = OD[i * ND + k]; r++; }
        if (r != ND) { lr = -INFINITY; sgn = 0; return; }
        int s2; ld += logdet_sign(B2.data(), ND, s2);
        sign = s1 * s2;
    } else {
        int M = NU;
        vector<double> A(M * M + 1);
        int ru = 0;
        vector<int> ups, dns;
        for (int i = 0; i < N; ++i) { if (s[i] == 1) ups.push_back(i); if (s[i] == 2) dns.push_back(i); }
        if ((int)ups.size() != M || (int)dns.size() != ND) { lr = -INFINITY; sgn = 0; return; }
        for (int a = 0; a < M; ++a) for (int b = 0; b < M; ++b) A[a * M + b] = F[ups[a] * N + dns[b]];
        ld = logdet_sign(A.data(), M, sign);
        (void)ru;
    }
    if (sign == 0) { lr = -INFINITY; sgn = 0; return; }
    lr = ld + jas; sgn = sign;
}

// ---------- connected configurations ----------
struct Move { vector<int8_t> s; double mel; };

static int jw_below(const int8_t *s, int o) {
    int cnt = 0;
    for (int p = 0; p < N; ++p) {
        if (s[p] == 2 && p < o) cnt++;
        if (s[p] == 1 && N + p < o) cnt++;
    }
    return cnt & 1;
}
// apply ops right-to-left; op = (create?, orbital). returns false if impossible
static bool apply_ops(const int8_t *s, const int *orb, const int *create, int nops, vector<int8_t> &out, int &sign) {
    out.assign(s, s + N); sign = 1;
    for (int q = nops - 1; q >= 0; --q) {
        int o = orb[q]; int site = o % N; int spin = o < N ? 2 : 1;
        if (create[q]) { if (out[site] != 0) return false; }
        else { if (out[site] != spin) return false; }
        if (jw_below(out.data(), o)) sign = -sign;
        out[site] = create[q] ? spin : 0;
    }
    return true;
}

static void connected(const int8_t *s, vector<Move> &mv, double &diag) {
    mv.clear(); diag = 0.0;
    vector<int8_t> out; int sign;
    int orb[4], cr[4];
    for (size_t b = 0; b < BI.size(); ++b) {
        int i = BI[b], j = BJ[b];
        if (s[i] && s[j] && s[i] != s[j]) diag -= 0.5 * JJ;
        for (int spin = 1; spin <= 2; ++spin) {
            int oi = spin == 2 ? i : N + i, oj = spin == 2 ? j : N + j;
            // -t c+_i c_j : right to left annihilate j then create i
            orb[0] = oi; cr[0] = 1; orb[1] = oj; cr[1] = 0;
            if (apply_ops(s, orb, cr, 2, out, sign)) mv.push_back({out, -1.0 * sign});
            orb[0] = oj; cr[0] = 1; orb[1] = oi; cr[1] = 0;
            if (apply_ops(s, orb, cr, 2, out, sign)) mv.push_back({out, -1.0 * sign});
        }
        // exchange: (a,b) = (i,j) and (j,i): c+_a up c_a dn c+_b dn c_b up
        for (int t = 0; t < 2; ++t) {
            int a = t == 0 ? i : j, bb = t == 0 ? j : i;
            // operators left to right: c+_a,up ; c_a,dn ; c+_b,dn ; c_b,up
            orb[0] = N + a; cr[0] = 1;
            orb[1] = a;     cr[1] = 0;
            orb[2] = bb;    cr[2] = 1;
            orb[3] = N + bb; cr[3] = 0;
            if (apply_ops(s, orb, cr, 4, out, sign)) mv.push_back({out, 0.5 * JJ * sign});
        }
    }
}

static double eloc_bare(const int8_t *s, double lr0, double sg0) {
    vector<Move> mv; double diag;
    connected(s, mv, diag);
    double e = diag;
    for (auto &m : mv) {
        double lr, sg; bare_log(m.s.data(), lr, sg);
        if (sg == 0) continue;
        e += m.mel * sg * sg0 * std::exp(lr - lr0);
    }
    return e;
}

static double factor(double el) {
    double d = el - ESHIFT;
    if (LDAMP > 0) d = std::tanh(LDAMP * d) / LDAMP;   // smooth clipping of the local-energy deviation
    return 1.0 + C1 * d + C2 * d * d;
}

// full log psi: returns log|psi|, sign
static void full_log(const int8_t *s, double &lr, double &sgn) {
    double b, sg; bare_log(s, b, sg);
    if (sg == 0) { lr = -INFINITY; sgn = 0; return; }
    if (C1 == 0 && C2 == 0) { lr = b; sgn = sg; return; }
    double el = eloc_bare(s, b, sg);
    double f = factor(el);
    if (f == 0) { lr = -INFINITY; sgn = 0; return; }
    lr = b + std::log(std::fabs(f)); sgn = sg * (f < 0 ? -1 : 1);
}

static void decode(const int8_t *x, int8_t *s) {
    for (int i = 0; i < N; ++i) {
        int dn = x[i], up = x[N + i];
        s[i] = up && dn ? 3 : (up ? 1 : (dn ? 2 : 0));
    }
}

// ---------------- parameters ----------------
static bool load(const char *path) {
    FILE *f = std::fopen(path, "rb");
    if (!f) return false;
    int32_t h[8];
    if (std::fread(h, 4, 8, f) != 8) return false;
    N = h[0]; NU = h[1]; ND = h[2]; MODE = h[3];
    int nb = h[4];
    vector<int32_t> bb(2 * nb);
    if (std::fread(bb.data(), 4, 2 * nb, f) != (size_t)2 * nb) return false;
    BI.resize(nb); BJ.resize(nb); NBR.assign(N, {});
    for (int b = 0; b < nb; ++b) { BI[b] = bb[2 * b]; BJ[b] = bb[2 * b + 1]; NBR[BI[b]].push_back(BJ[b]); NBR[BJ[b]].push_back(BI[b]); }
    double hd[6];
    if (std::fread(hd, 8, 6, f) != 6) return false;
    JJ = hd[0]; C1 = hd[1]; C2 = hd[2]; ESHIFT = hd[3]; LDAMP = hd[4];
    auto rd = [&](vector<double> &v, size_t n) { v.assign(n, 0.0); return std::fread(v.data(), 8, n, f) == n; };
    bool ok = rd(OU, (size_t)N * NU) && rd(OD, (size_t)N * ND) && rd(F, (size_t)N * N) && rd(VHH, (size_t)N * N) && rd(VSS, (size_t)N * N) && rd(VHS, (size_t)N * N);
    std::fclose(f);
    return ok;
}

extern "C" int qmbl_init(const char *path) { return load(path) ? 0 : 1; }

extern "C" void logpsi(const int8_t *x, int n_conf, int n_sites, double *re, double *im) {
    vector<int8_t> s(N);
    for (int k = 0; k < n_conf; ++k) {
        decode(x + (size_t)k * n_sites, s.data());
        double lr, sg; full_log(s.data(), lr, sg);
        re[k] = lr; im[k] = sg < 0 ? M_PI : 0.0;
    }
}

// local energy of the full state for internal sampling; x in site-code form
extern "C" double eloc_codes(const int8_t *s) {
    double lr, sg; full_log(s, lr, sg);
    if (sg == 0) return NAN;
    vector<Move> mv; double diag;
    connected(s, mv, diag);
    double e = diag;
    for (auto &m : mv) {
        double l2, s2; full_log(m.s.data(), l2, s2);
        if (s2 == 0) continue;
        e += m.mel * s2 * sg * std::exp(l2 - lr);
    }
    return e;
}
extern "C" void logpsi_codes(const int8_t *s, double *lr, double *sg) { double g; full_log(s, *lr, g); *sg = g; }

// ------------- sampler + measurement -------------
// returns nothing; writes samples of local energy. simple Metropolis with nearest-neighbour and random exchanges.
struct Stats { double mean, err, var; double hill; long n; };

static uint64_t rng_state;
static inline uint64_t xr() { uint64_t x = rng_state; x ^= x << 13; x ^= x >> 7; x ^= x << 17; return rng_state = x; }
static inline double urand() { return (xr() >> 11) * (1.0 / 9007199254740992.0); }

extern "C" int vmc_run(uint64_t seed, int nwalk, int burn, int nsweep, int thin, const char *out) {
    rng_state = seed * 0x9E3779B97F4A7C15ULL + 12345; for (int i = 0; i < 10; i++) xr();
    vector<vector<int8_t>> W(nwalk, vector<int8_t>(N));
    vector<double> LR(nwalk), SG(nwalk);
    for (int w = 0; w < nwalk; ++w) {
        vector<int8_t> base;
        for (int k = 0; k < NU; ++k) base.push_back(1);
        for (int k = 0; k < ND; ++k) base.push_back(2);
        while ((int)base.size() < N) base.push_back(0);
        for (int k = N - 1; k > 0; --k) { int j = xr() % (k + 1); std::swap(base[k], base[j]); }
        W[w] = base;
        int tries = 0;
        while (true) {
            double lr, sg; full_log(W[w].data(), lr, sg);
            if (sg != 0 && std::isfinite(lr)) { LR[w] = lr; SG[w] = sg; break; }
            for (int k = N - 1; k > 0; --k) { int j = xr() % (k + 1); std::swap(W[w][k], W[w][j]); }
            if (++tries > 100000) return 2;
        }
    }
    long acc = 0, prop = 0;
    auto sweep = [&]() {
        for (int w = 0; w < nwalk; ++w) {
            for (int step = 0; step < N; ++step) {
                int i = xr() % N, j;
                if (urand() < 0.7) { auto &nb = NBR[i]; j = nb[xr() % nb.size()]; } else j = xr() % N;
                if (i == j || W[w][i] == W[w][j]) continue;
                std::swap(W[w][i], W[w][j]);
                double lr, sg; full_log(W[w].data(), lr, sg);
                prop++;
                if (sg != 0 && std::log(urand()) < 2 * (lr - LR[w])) { LR[w] = lr; SG[w] = sg; acc++; }
                else std::swap(W[w][i], W[w][j]);
            }
        }
    };
    for (int b = 0; b < burn; ++b) sweep();
    vector<double> EL;
    vector<double> walkmean(nwalk, 0.0);
    int nmeas = 0;
    for (int it = 0; it < nsweep; ++it) {
        for (int t = 0; t < thin; ++t) sweep();
        for (int w = 0; w < nwalk; ++w) EL.push_back(eloc_codes(W[w].data()));
        nmeas++;
    }
    // statistics: mean over all, error from block means over sweeps (walks pooled)
    long n = EL.size();
    double mean = 0; for (double e : EL) mean += e; mean /= n;
    double var = 0; for (double e : EL) var += (e - mean) * (e - mean); var /= (n - 1);
    int nbk = nmeas;
    vector<double> bm(nbk, 0.0);
    for (int m = 0; m < nmeas; ++m) { double s = 0; for (int w = 0; w < nwalk; ++w) s += EL[(size_t)m * nwalk + w]; bm[m] = s / nwalk; }
    // bin blocks to reduce autocorrelation: bins of 10
    int bs = 10, nbins = nbk / bs;
    double err;
    if (nbins >= 4) {
        vector<double> bins(nbins, 0);
        for (int b = 0; b < nbins; ++b) { for (int k = 0; k < bs; ++k) bins[b] += bm[b * bs + k]; bins[b] /= bs; }
        double m2 = 0, mm = 0; for (double v : bins) mm += v; mm /= nbins;
        for (double v : bins) m2 += (v - mm) * (v - mm);
        err = std::sqrt(m2 / (nbins - 1) / nbins);
    } else err = std::sqrt(var / n);
    // Hill index k = sqrt(n): tail of |E - median|
    vector<double> srt = EL; std::sort(srt.begin(), srt.end());
    double med = srt[n / 2];
    vector<double> dev(n); for (long k = 0; k < n; ++k) dev[k] = std::fabs(EL[k] - med);
    std::sort(dev.begin(), dev.end(), std::greater<double>());
    int kk = (int)std::sqrt((double)n);
    double hill = 0;
    if (kk >= 2 && dev[kk] > 0) { double s = 0; for (int k = 0; k < kk; ++k) s += std::log(dev[k] / dev[kk]); hill = kk / s; }
    FILE *fo = std::fopen(out, "w");
    if (fo) { for (double e : EL) std::fprintf(fo, "%.12g\n", e); std::fclose(fo); }
    std::printf("{\"n\": %ld, \"mean\": %.10f, \"err\": %.3e, \"var\": %.6e, \"hill\": %.3f, \"acc\": %.3f, \"per_site\": %.10f}\n",
                n, mean, err, var, hill, prop ? (double)acc / prop : 0.0, mean / N);
    return 0;
}
