#include <bits/stdc++.h>
using namespace std;
typedef double dbl;

static uint64_t rng_s[4];
static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t rnd64() {
    const uint64_t result = rotl(rng_s[1] * 5, 7) * 9;
    const uint64_t t = rng_s[1] << 17;
    rng_s[2] ^= rng_s[0]; rng_s[3] ^= rng_s[1]; rng_s[1] ^= rng_s[2]; rng_s[0] ^= rng_s[3];
    rng_s[2] ^= t; rng_s[3] = rotl(rng_s[3], 45);
    return result;
}
static inline dbl urand() { return (rnd64() >> 11) * 0x1.0p-53; }
static void seed_rng(uint64_t s) {
    for (int i = 0; i < 4; i++) { s += 0x9E3779B97F4A7C15ULL; uint64_t z = s; z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; rng_s[i] = z ^ (z >> 31); }
    for (int i = 0; i < 20; i++) rnd64();
}

int Lx, Ly, Ns, Nf;
dbl Uhub = 8.0;
dbl T2 = 0.0;
char BX = 'O', BY = 'O';
vector<tuple<int,int,dbl>> hops; // a, b, t (positive hopping amplitude, includes t2)
vector<pair<int,int>> bonds;
vector<vector<int>> nbr;

static void jacobi(vector<dbl>& A, int n, vector<dbl>& eval, vector<dbl>& evec) {
    evec.assign(n * n, 0.0);
    for (int i = 0; i < n; i++) evec[i * n + i] = 1.0;
    for (int sweep = 0; sweep < 200; sweep++) {
        dbl off = 0;
        for (int p = 0; p < n; p++) for (int q = p + 1; q < n; q++) off += A[p * n + q] * A[p * n + q];
        if (off < 1e-26) break;
        for (int p = 0; p < n; p++) for (int q = p + 1; q < n; q++) {
            dbl apq = A[p * n + q];
            if (fabs(apq) < 1e-300) continue;
            dbl app = A[p * n + p], aqq = A[q * n + q];
            dbl tau = (aqq - app) / (2 * apq);
            dbl t = (tau >= 0 ? 1.0 : -1.0) / (fabs(tau) + sqrt(1 + tau * tau));
            dbl c = 1 / sqrt(1 + t * t), s = t * c;
            for (int k = 0; k < n; k++) { dbl akp = A[k * n + p], akq = A[k * n + q]; A[k * n + p] = c * akp - s * akq; A[k * n + q] = s * akp + c * akq; }
            for (int k = 0; k < n; k++) { dbl apk = A[p * n + k], aqk = A[q * n + k]; A[p * n + k] = c * apk - s * aqk; A[q * n + k] = s * apk + c * aqk; }
            for (int k = 0; k < n; k++) { dbl vkp = evec[k * n + p], vkq = evec[k * n + q]; evec[k * n + p] = c * vkp - s * vkq; evec[k * n + q] = s * vkp + c * vkq; }
        }
    }
    eval.resize(n);
    for (int i = 0; i < n; i++) eval[i] = A[i * n + i];
    vector<int> idx(n); iota(idx.begin(), idx.end(), 0);
    sort(idx.begin(), idx.end(), [&](int a, int b) { return eval[a] < eval[b]; });
    vector<dbl> e2(n), v2(n * n);
    for (int j = 0; j < n; j++) { e2[j] = eval[idx[j]]; for (int k = 0; k < n; k++) v2[k * n + j] = evec[k * n + idx[j]]; }
    eval = e2; evec = v2;
}

struct Params {
    dbl g = 0;
    vector<dbl> vc, vs;      // Ns*Ns symmetric, zero diagonal
    vector<dbl> orb[2];      // Nf x Ns
};

vector<int> pair_index; int npair;
static void build_pairs() {
    pair_index.assign(Ns * Ns, -1); npair = 0;
    for (int i = 0; i < Ns; i++) for (int j = i + 1; j < Ns; j++) { pair_index[i * Ns + j] = pair_index[j * Ns + i] = npair++; }
}

// ---------- parameter vector packing ----------
// layout: g | vc pairs | vs pairs | orb up | orb dn
static void pack(const Params& P, vector<dbl>& v) {
    v.assign(1 + 2 * npair + 2 * Nf * Ns, 0.0);
    v[0] = P.g;
    for (int i = 0; i < Ns; i++) for (int j = i + 1; j < Ns; j++) { int p = pair_index[i * Ns + j]; v[1 + p] = P.vc[i * Ns + j]; v[1 + npair + p] = P.vs[i * Ns + j]; }
    for (int s = 0; s < 2; s++) for (int k = 0; k < Nf * Ns; k++) v[1 + 2 * npair + s * Nf * Ns + k] = P.orb[s][k];
}
static void unpack(const vector<dbl>& v, Params& P) {
    P.g = v[0];
    P.vc.assign(Ns * Ns, 0); P.vs.assign(Ns * Ns, 0);
    for (int i = 0; i < Ns; i++) for (int j = i + 1; j < Ns; j++) { int p = pair_index[i * Ns + j]; P.vc[i * Ns + j] = P.vc[j * Ns + i] = v[1 + p]; P.vs[i * Ns + j] = P.vs[j * Ns + i] = v[1 + npair + p]; }
    for (int s = 0; s < 2; s++) { P.orb[s].assign(v.begin() + 1 + 2 * npair + s * Nf * Ns, v.begin() + 1 + 2 * npair + (s + 1) * Nf * Ns); }
}

// ---------- LU ----------
static bool lu_inverse(vector<dbl> A, int n, vector<dbl>& inv, dbl& logabs, int& sign) {
    vector<int> piv(n);
    sign = 1; logabs = 0;
    for (int k = 0; k < n; k++) {
        int p = k; dbl mx = fabs(A[k * n + k]);
        for (int i = k + 1; i < n; i++) if (fabs(A[i * n + k]) > mx) { mx = fabs(A[i * n + k]); p = i; }
        if (mx < 1e-300) return false;
        piv[k] = p;
        if (p != k) { for (int j = 0; j < n; j++) swap(A[k * n + j], A[p * n + j]); sign = -sign; }
        dbl akk = A[k * n + k];
        logabs += log(fabs(akk)); if (akk < 0) sign = -sign;
        for (int i = k + 1; i < n; i++) { dbl f = A[i * n + k] / akk; A[i * n + k] = f; for (int j = k + 1; j < n; j++) A[i * n + j] -= f * A[k * n + j]; }
    }
    inv.assign(n * n, 0.0);
    vector<dbl> col(n);
    for (int c = 0; c < n; c++) {
        // solve A x = P e_c ; apply permutation as we go
        for (int i = 0; i < n; i++) col[i] = 0;
        col[c] = 1;
        for (int k = 0; k < n; k++) { if (piv[k] != k) swap(col[k], col[piv[k]]); }
        for (int i = 0; i < n; i++) for (int j = 0; j < i; j++) col[i] -= A[i * n + j] * col[j];
        for (int i = n - 1; i >= 0; i--) { for (int j = i + 1; j < n; j++) col[i] -= A[i * n + j] * col[j]; col[i] /= A[i * n + i]; }
        for (int i = 0; i < n; i++) inv[i * n + c] = col[i];
    }
    return true;
}

struct Walker {
    int8_t occ[2][512];
    int elist[2][512];   // site of electron p
    int col[2][512];     // electron index at site, -1 if empty
    vector<dbl> inv[2];  // Nf x Nf, inv[p*Nf + k]
    dbl logabs; int sign;
    dbl Wc[512], Ws[512];
    dbl jval;
    long since_refresh = 0;
};

struct Model {
    Params P;
    vector<dbl> SVc, SVs; // not used
};

static dbl jastrow_full(const Params& P, const Walker& w) {
    dbl nd = 0;
    for (int i = 0; i < Ns; i++) nd += w.occ[0][i] * w.occ[1][i];
    dbl jc = 0, js = 0;
    for (int i = 0; i < Ns; i++) {
        dbl ni = w.occ[0][i] + w.occ[1][i];
        dbl si = (int)w.occ[1][i] - (int)w.occ[0][i];
        jc += ni * w.Wc[i]; js += si * w.Ws[i];
    }
    return P.g * nd + 0.5 * jc + 0.5 * js;
}
static void jastrow_fields(const Params& P, Walker& w) {
    for (int i = 0; i < Ns; i++) {
        dbl c = 0, s = 0;
        for (int j = 0; j < Ns; j++) {
            dbl nj = w.occ[0][j] + w.occ[1][j];
            dbl sj = (int)w.occ[1][j] - (int)w.occ[0][j];
            c += P.vc[i * Ns + j] * nj; s += P.vs[i * Ns + j] * sj;
        }
        w.Wc[i] = c; w.Ws[i] = s;
    }
    w.jval = jastrow_full(P, w);
}

static bool det_full(const Params& P, Walker& w, dbl& la, int& sg) {
    la = 0; sg = 1;
    for (int s = 0; s < 2; s++) {
        vector<dbl> A(Nf * Nf);
        for (int k = 0; k < Nf; k++) for (int p = 0; p < Nf; p++) A[k * Nf + p] = P.orb[s][k * Ns + w.elist[s][p]];
        dbl l; int g;
        if (!lu_inverse(A, Nf, w.inv[s], l, g)) return false;
        la += l; sg *= g;
    }
    return true;
}

static bool refresh(const Params& P, Walker& w) {
    dbl la; int sg;
    if (!det_full(P, w, la, sg)) return false;
    jastrow_fields(P, w);
    w.logabs = la + w.jval; w.sign = sg;
    w.since_refresh = 0;
    return true;
}

static void init_walker(const Params& P, Walker& w) {
    for (int s = 0; s < 2; s++) {
        vector<int> sites(Ns); iota(sites.begin(), sites.end(), 0);
        for (int i = Ns - 1; i > 0; i--) { int j = rnd64() % (i + 1); swap(sites[i], sites[j]); }
        memset(w.occ[s], 0, Ns);
        for (int i = 0; i < Ns; i++) w.col[s][i] = -1;
        for (int p = 0; p < Nf; p++) { int st = sites[p]; w.elist[s][p] = st; w.occ[s][st] = 1; w.col[s][st] = p; }
        w.inv[s].assign(Nf * Nf, 0);
    }
    // ensure nonzero det: retry
    for (int tries = 0; tries < 1000; tries++) {
        if (refresh(P, w)) return;
        for (int s = 0; s < 2; s++) {
            vector<int> sites(Ns); iota(sites.begin(), sites.end(), 0);
            for (int i = Ns - 1; i > 0; i--) { int j = rnd64() % (i + 1); swap(sites[i], sites[j]); }
            memset(w.occ[s], 0, Ns);
            for (int i = 0; i < Ns; i++) w.col[s][i] = -1;
            for (int p = 0; p < Nf; p++) { int st = sites[p]; w.elist[s][p] = st; w.occ[s][st] = 1; w.col[s][st] = p; }
        }
    }
    fprintf(stderr, "cannot init walker\n"); exit(1);
}

// compute ratio for moving spin s electron at site i to site j (j empty for spin s). Does not modify.
static dbl det_ratio(const Params& P, const Walker& w, int s, int p, int j, vector<dbl>& u) {
    u.resize(Nf);
    dbl r = 0;
    for (int q = 0; q < Nf; q++) {
        dbl acc = 0;
        const dbl* row = &w.inv[s][q * Nf];
        for (int k = 0; k < Nf; k++) acc += row[k] * P.orb[s][k * Ns + j];
        u[q] = acc;
    }
    r = u[p];
    return r;
}

static dbl jastrow_delta(const Params& P, const Walker& w, int s, int i, int j) {
    // electron of spin s moves i -> j. density: n_i -= 1, n_j += 1. spin: s_i -= sigma, s_j += sigma, sigma=+1 up, -1 down
    int sigma = (s == 1) ? 1 : -1;
    dbl di = P.vc[i * Ns + i], dj = P.vc[j * Ns + j]; // zero
    (void)di; (void)dj;
    dbl dcharge = -w.Wc[i] + w.Wc[j] - P.vc[i * Ns + j]; // 1/2 * ( -2 Wc_i + 2 Wc_j - 2 vc_ij )... derive below
    // J_c = 1/2 n^T Vc n. delta n: -1 at i, +1 at j.
    // delta = 1/2 * 2 * (delta n . Wc) + 1/2 delta n^T Vc delta n = -Wc_i + Wc_j + 1/2 (Vc_ii + Vc_jj - 2 Vc_ij) = -Wc_i + Wc_j - Vc_ij
    dbl dspin_field_i = w.Ws[i], dspin_field_j = w.Ws[j];
    // delta s: -sigma at i, +sigma at j
    // delta = delta s . Ws + 1/2 delta s^T Vs delta s = -sigma Ws_i + sigma Ws_j + 1/2 (sigma^2 Vs_ii + sigma^2 Vs_jj - 2 sigma^2 Vs_ij)
    dbl dspin = -sigma * dspin_field_i + sigma * dspin_field_j - P.vs[i * Ns + j];
    // Gutzwiller
    int oi = w.occ[1 - s][i], oj = w.occ[1 - s][j];
    dbl dg = P.g * ((dbl)oj - (dbl)oi); // doublon at i removed if oi, created at j if oj
    return dg + dcharge + dspin;
}

static void apply_move(const Params& P, Walker& w, int s, int p, int i, int j, dbl r, const vector<dbl>& u, dbl dj) {
    // update inverse
    dbl invr = 1.0 / r;
    vector<dbl> rowp(w.inv[s].begin() + p * Nf, w.inv[s].begin() + (p + 1) * Nf);
    for (int q = 0; q < Nf; q++) {
        dbl coef = (u[q] - (q == p ? 1.0 : 0.0)) * invr;
        if (coef == 0) continue;
        dbl* row = &w.inv[s][q * Nf];
        for (int k = 0; k < Nf; k++) row[k] -= coef * rowp[k];
    }
    w.occ[s][i] = 0; w.occ[s][j] = 1;
    w.col[s][i] = -1; w.col[s][j] = p;
    w.elist[s][p] = j;
    // update fields
    int sigma = (s == 1) ? 1 : -1;
    for (int a = 0; a < Ns; a++) {
        w.Wc[a] += -P.vc[a * Ns + i] + P.vc[a * Ns + j];
        w.Ws[a] += sigma * (-P.vs[a * Ns + i] + P.vs[a * Ns + j]);
    }
    w.jval += dj;
    w.logabs += log(fabs(r)) + dj;
    if (r < 0) w.sign = -w.sign;
    w.since_refresh++;
}

struct Move { int s, p, i, j; };

static void propose(const Walker& w, Move& m) {
    for (int tries = 0; tries < 1; tries++) {
        int b = rnd64() % bonds.size();
        int s = rnd64() & 1;
        int a = bonds[b].first, c = bonds[b].second;
        if (w.occ[s][a] != w.occ[s][c]) {
            int i = w.occ[s][a] ? a : c, j = w.occ[s][a] ? c : a;
            m = {s, w.col[s][i], i, j}; return;
        }
    }
    m = {-1, -1, -1, -1};
}
static void propose_old(const Walker& w, Move& m) {
    // pick random electron, random neighbour empty for that spin
    for (int tries = 0; tries < 10000; tries++) {
        int s = rnd64() & 1;
        int p = rnd64() % Nf;
        int i = w.elist[s][p];
        const auto& nb = nbr[i];
        int j = nb[rnd64() % nb.size()];
        if (!w.occ[s][j]) { m = {s, p, i, j}; return; }
    }
    m = {-1, -1, -1, -1};
}

// returns true if accepted
static bool metropolis(const Params& P, Walker& w, vector<dbl>& u, bool force=false) {
    Move m; propose(w, m);
    if (m.s < 0) return false;
    dbl r = det_ratio(P, w, m.s, m.p, m.j, u);
    if (r == 0 || !isfinite(r)) return false;
    dbl dj = jastrow_delta(P, w, m.s, m.i, m.j);
    dbl logr = 2 * (log(fabs(r)) + dj);
    if (force || logr >= 0 || urand() < exp(logr)) {
        apply_move(P, w, m.s, m.p, m.i, m.j, r, u, dj);
        if (w.since_refresh > 200) refresh(P, w);
        return true;
    }
    return false;
}

// local energy and derivative accumulators
struct SampleOut {
    dbl eloc;
    vector<dbl> dlog; // derivative of log|psi| wrt params, same layout
};

static void local_energy(const Params& P, Walker& w, dbl& E, vector<dbl>* deriv_avg, vector<dbl>& u) {
    dbl nd = 0;
    for (int i = 0; i < Ns; i++) nd += w.occ[0][i] * w.occ[1][i];
    dbl Ekin = 0;
    // derivative of log psi: we'll accumulate weighted ratios if needed
    int np = 1 + 2 * npair + 2 * Nf * Ns;
    vector<dbl> dpsi_over; // sum_conn (psi'/psi) * dlog(psi') ... handled separately
    static thread_local vector<dbl> acc;
    if (deriv_avg) acc.assign(np, 0.0);
    for (auto [a, b, tt] : hops) {
        for (int s = 0; s < 2; s++) {
            int from = -1, to = -1;
            if (w.occ[s][a] && !w.occ[s][b]) { from = a; to = b; }
            else if (w.occ[s][b] && !w.occ[s][a]) { from = b; to = a; }
            else continue;
            int p = w.col[s][from];
            dbl r = det_ratio(P, w, s, p, to, u);
            dbl dj = jastrow_delta(P, w, s, from, to);
            dbl ratio = r * exp(dj); // psi(x')/psi(x), includes sign
            Ekin += -tt * ratio; // t = 1, matrix element -t for neighbour hop? 
            // The Hamiltonian term is -t (c_b^dag c_a + h.c.). The amplitude ratio already includes fermionic sign.
            // Connected matrix element = -t * (fermion sign included in ratio). Yes Ekin += -ratio.
            if (deriv_avg) {
                // contribution of this connection to derivative of local energy? No: we need O = d log psi / d theta of current config,
                // and for energy gradient, <O E> - <O><E>. O is derivative at current configuration only. So compute O once outside.
            }
        }
    }
    E = Uhub * nd + Ekin;
}

// derivative of log|psi| wrt parameters at current configuration
static void derivatives(const Params& P, const Walker& w, vector<dbl>& d) {
    int np = 1 + 2 * npair + 2 * Nf * Ns;
    d.assign(np, 0.0);
    dbl ndbl = 0;
    for (int i = 0; i < Ns; i++) ndbl += w.occ[0][i] * w.occ[1][i];
    d[0] = ndbl;
    for (int i = 0; i < Ns; i++) {
        dbl ni = w.occ[0][i] + w.occ[1][i];
        dbl si = (int)w.occ[1][i] - (int)w.occ[0][i];
        for (int j = i + 1; j < Ns; j++) {
            dbl nj = w.occ[0][j] + w.occ[1][j];
            dbl sj = (int)w.occ[1][j] - (int)w.occ[0][j];
            int p = pair_index[i * Ns + j];
            d[1 + p] = ni * nj;
            d[1 + npair + p] = si * sj;
        }
    }
    // orbital: d ln det / d orb[k, site] = inv[p, k] if site occupied by electron p
    for (int s = 0; s < 2; s++) {
        int base = 1 + 2 * npair + s * Nf * Ns;
        for (int p = 0; p < Nf; p++) {
            int site = w.elist[s][p];
            for (int k = 0; k < Nf; k++) d[base + k * Ns + site] += w.inv[s][p * Nf + k];
        }
    }
}

static void save_params(const string& path, const Params& P) {
    vector<dbl> v; pack(P, v);
    FILE* f = fopen(path.c_str(), "wb");
    int hdr[4] = {Lx, Ly, Ns, Nf};
    fwrite(hdr, sizeof(int), 4, f);
    int n = v.size(); fwrite(&n, sizeof(int), 1, f);
    fwrite(v.data(), sizeof(dbl), n, f);
    fclose(f);
}
static bool load_params(const string& path, Params& P) {
    FILE* f = fopen(path.c_str(), "rb");
    if (!f) return false;
    int hdr[4]; if (fread(hdr, sizeof(int), 4, f) != 4) return false;
    int n; fread(&n, sizeof(int), 1, f);
    vector<dbl> v(n); fread(v.data(), sizeof(dbl), n, f);
    fclose(f);
    unpack(v, P);
    return true;
}

// ---------- mean field ----------
static void hopping_matrix(vector<dbl>& T) {
    T.assign(Ns * Ns, 0.0);
    for (auto [a, b, tt] : hops) { T[a * Ns + b] -= tt; T[b * Ns + a] -= tt; }
}

struct MFOpt { string kind; dbl m; int period; int dir; dbl noise; };

static void mf_orbitals(const MFOpt& o, uint64_t seed, Params& P, dbl& emf) {
    seed_rng(seed);
    vector<dbl> T; hopping_matrix(T);
    vector<dbl> nu(Ns, (dbl)Nf / Ns), nd(Ns, (dbl)Nf / Ns);
    for (int i = 0; i < Ns; i++) {
        int x = i / Ly, y = i % Ly;
        dbl stag = ((x + y) & 1) ? -1 : 1;
        dbl mod = 0;
        if (o.kind == "af") mod = o.m * stag;
        else if (o.kind == "stripe") {
            int c = (o.dir == 0) ? x : y;
            // spin stripe with charge modulation: spin flips every period/2? Use cos
            mod = o.m * stag * cos(2 * M_PI * c / o.period);
        } else if (o.kind == "ferro") mod = 0;
        nu[i] += 0.5 * mod; nd[i] -= 0.5 * mod;
        nu[i] += o.noise * (urand() - 0.5);
        nd[i] += o.noise * (urand() - 0.5);
    }
    dbl mix = 0.3;
    vector<dbl> eu, ed, vu, vd;
    for (int it = 0; it < 400; it++) {
        vector<dbl> Hu = T, Hd = T;
        for (int i = 0; i < Ns; i++) { Hu[i * Ns + i] += Uhub * nd[i]; Hd[i * Ns + i] += Uhub * nu[i]; }
        jacobi(Hu, Ns, eu, vu);
        jacobi(Hd, Ns, ed, vd);
        vector<dbl> nun(Ns, 0), ndn(Ns, 0);
        for (int i = 0; i < Ns; i++) for (int k = 0; k < Nf; k++) { nun[i] += vu[i * Ns + k] * vu[i * Ns + k]; ndn[i] += vd[i * Ns + k] * vd[i * Ns + k]; }
        dbl diff = 0;
        for (int i = 0; i < Ns; i++) { diff += fabs(nun[i] - nu[i]) + fabs(ndn[i] - nd[i]); nu[i] = (1 - mix) * nu[i] + mix * nun[i]; nd[i] = (1 - mix) * nd[i] + mix * ndn[i]; }
        if (diff < 1e-10) break;
    }
    // recompute
    vector<dbl> Hu = T, Hd = T;
    for (int i = 0; i < Ns; i++) { Hu[i * Ns + i] += Uhub * nd[i]; Hd[i * Ns + i] += Uhub * nu[i]; }
    jacobi(Hu, Ns, eu, vu);
    jacobi(Hd, Ns, ed, vd);
    for (int s = 0; s < 2; s++) {
        P.orb[s].assign(Nf * Ns, 0);
        vector<dbl>& v = (s == 1) ? vu : vd;
        for (int k = 0; k < Nf; k++) for (int i = 0; i < Ns; i++) P.orb[s][k * Ns + i] = v[i * Ns + k];
    }
    // HF energy estimate
    dbl e = 0;
    for (int k = 0; k < Nf; k++) e += eu[k] + ed[k];
    for (int i = 0; i < Ns; i++) e -= Uhub * nu[i] * nd[i];
    emf = e;
}

// ---------- sampling driver ----------
struct Stats { dbl mean, err, var; long n; };

static Stats measure(const Params& P, vector<Walker>& ws, int sweeps_between, int nsamp, int therm, bool keep_deriv, vector<vector<dbl>>* O, vector<dbl>* El) {
    vector<dbl> u;
    long acc = 0, tot = 0;
    auto sweep = [&]() {
        for (auto& w : ws) for (int k = 0; k < Ns; k++) { tot++; acc += metropolis(P, w, u); }
    };
    for (int t = 0; t < therm; t++) sweep();
    vector<dbl> es;
    if (O) O->clear();
    if (El) El->clear();
    vector<dbl> d;
    for (int it = 0; it < nsamp; it++) {
        for (int s = 0; s < sweeps_between; s++) sweep();
        for (auto& w : ws) {
            dbl E; local_energy(P, w, E, nullptr, u);
            es.push_back(E);
            if (keep_deriv) { derivatives(P, w, d); if (O) O->push_back(d); if (El) El->push_back(E); }
        }
    }
    dbl mean = 0; for (dbl e : es) mean += e; mean /= es.size();
    dbl var = 0; for (dbl e : es) var += (e - mean) * (e - mean); var /= es.size();
    // block error: blocks of ws.size()*? use simple blocking over sequence
    int nb = 20; int bl = es.size() / nb;
    dbl bvar = 0;
    if (bl > 0) {
        vector<dbl> bm(nb);
        for (int b = 0; b < nb; b++) { dbl s = 0; for (int i = 0; i < bl; i++) s += es[b * bl + i]; bm[b] = s / bl; }
        dbl mm = 0; for (dbl x : bm) mm += x; mm /= nb;
        for (dbl x : bm) bvar += (x - mm) * (x - mm); bvar /= (nb - 1);
    }
    Stats st; st.mean = mean; st.var = var; st.n = es.size();
    st.err = bl > 0 ? sqrt(bvar / nb) : sqrt(var / es.size());
    fprintf(stderr, "accept %.3f\n", (dbl)acc / max(1L, tot));
    return st;
}

// solve linear system
static bool solve(vector<dbl> A, vector<dbl> b, int n, vector<dbl>& x) {
    for (int k = 0; k < n; k++) {
        int p = k; for (int i = k + 1; i < n; i++) if (fabs(A[i * n + k]) > fabs(A[p * n + k])) p = i;
        if (fabs(A[p * n + k]) < 1e-300) return false;
        if (p != k) { for (int j = 0; j < n; j++) swap(A[k * n + j], A[p * n + j]); swap(b[k], b[p]); }
        for (int i = k + 1; i < n; i++) { dbl f = A[i * n + k] / A[k * n + k]; for (int j = k; j < n; j++) A[i * n + j] -= f * A[k * n + j]; b[i] -= f * b[k]; }
    }
    x.assign(n, 0);
    for (int i = n - 1; i >= 0; i--) { dbl s = b[i]; for (int j = i + 1; j < n; j++) s -= A[i * n + j] * x[j]; x[i] = s / A[i * n + i]; }
    return true;
}

static void setup_lattice() {
    Ns = Lx * Ly;
    bonds.clear(); nbr.assign(Ns, {}); hops.clear();
    set<pair<int,int>> seen1, seen2;
    auto add = [&](int x, int y, int dx, int dy, dbl t, bool nn)->void {
        int x2 = x + dx, y2 = y + dy;
        if (x2 < 0 || x2 >= Lx) { if (BX == 'O') return; x2 = (x2 + Lx) % Lx; }
        if (y2 < 0 || y2 >= Ly) { if (BY == 'O') return; y2 = (y2 + Ly) % Ly; }
        int i = x * Ly + y, j = x2 * Ly + y2;
        if (i == j) return;
        auto key = make_pair(min(i, j), max(i, j));
        auto& seen = nn ? seen1 : seen2;
        if (seen.count(key)) return;
        seen.insert(key);
        if (nn) { bonds.push_back({i, j}); hops.push_back({i, j, 1.0}); }
        else if (T2 != 0.0) hops.push_back({i, j, T2});
    };
    for (int x = 0; x < Lx; x++) for (int y = 0; y < Ly; y++) {
        add(x, y, 1, 0, 1.0, true);
        add(x, y, 0, 1, 1.0, true);
    }
    for (int x = 0; x < Lx; x++) for (int y = 0; y < Ly; y++) {
        add(x, y, 1, 1, T2, false);
        add(x, y, 1, -1, T2, false);
    }
    for (auto [a, b] : bonds) { nbr[a].push_back(b); nbr[b].push_back(a); }
    build_pairs();
}

// ---- one-step Lanczos: psi1(x) = (1 + alpha * E_loc(x)) psi(x) ----
static dbl mult_factor(dbl alpha, dbl E) { return 1.0 + alpha * E; }
static bool metropolis_l(const Params& P, Walker& w, vector<dbl>& u, dbl alpha) {
    int s, i, j;
    {
        int b = rnd64() % bonds.size();
        s = rnd64() & 1;
        int a = bonds[b].first, c = bonds[b].second;
        if (w.occ[s][a] == w.occ[s][c]) return false;
        i = w.occ[s][a] ? a : c; j = w.occ[s][a] ? c : a;
    }
    int p = w.col[s][i];
    dbl r = det_ratio(P, w, s, p, j, u);
    if (r == 0 || !isfinite(r)) return false;
    dbl dj = jastrow_delta(P, w, s, i, j);
    dbl E0; local_energy(P, w, E0, nullptr, u);
    Walker w2 = w;
    apply_move(P, w2, s, p, i, j, r, u, dj);
    refresh(P, w2);
    dbl E1; local_energy(P, w2, E1, nullptr, u);
    dbl f0 = mult_factor(alpha, E0), f1 = mult_factor(alpha, E1);
    if (f1 == 0) return false;
    dbl logr = 2 * (log(fabs(r)) + dj + log(fabs(f1)) - log(fabs(f0)));
    if (logr >= 0 || urand() < exp(logr)) { w = w2; return true; }
    return false;
}
// local energy of psi1 at w: diagonal + sum_y H_xy psi(y)/psi(x) * f(y)/f(x)
static void local_energy_l(const Params& P, Walker& w, dbl alpha, dbl& E1out, vector<dbl>& u) {
    dbl nd = 0;
    for (int i = 0; i < Ns; i++) nd += w.occ[0][i] * w.occ[1][i];
    dbl E0; local_energy(P, w, E0, nullptr, u);
    dbl f0 = mult_factor(alpha, E0);
    dbl acc = Uhub * nd;
    for (auto [a, b, tt] : hops) {
        for (int s = 0; s < 2; s++) {
            int from = -1, to = -1;
            if (w.occ[s][a] && !w.occ[s][b]) { from = a; to = b; }
            else if (w.occ[s][b] && !w.occ[s][a]) { from = b; to = a; }
            else continue;
            int p = w.col[s][from];
            dbl r = det_ratio(P, w, s, p, to, u);
            if (r == 0) continue;
            dbl dj = jastrow_delta(P, w, s, from, to);
            dbl ratio = r * exp(dj);
            Walker w2 = w;
            apply_move(P, w2, s, p, from, to, r, u, dj);
            refresh(P, w2);
            dbl Ey; local_energy(P, w2, Ey, nullptr, u);
            acc += -ratio * mult_factor(alpha, Ey) / f0;
        }
    }
    E1out = acc;
}

int main(int argc, char** argv) {
    string mode = argc > 1 ? argv[1] : "help";
    map<string, string> opt;
    for (int i = 2; i < argc; i++) { string a = argv[i]; if (a.rfind("--", 0) == 0 && i + 1 < argc) opt[a.substr(2)] = argv[++i]; }
    auto geti = [&](string k, int d) { return opt.count(k) ? atoi(opt[k].c_str()) : d; };
    auto getd = [&](string k, dbl d) { return opt.count(k) ? atof(opt[k].c_str()) : d; };
    auto gets = [&](string k, string d) { return opt.count(k) ? opt[k] : d; };
    Lx = geti("lx", 8); Ly = geti("ly", 16); Nf = geti("nf", 60); Uhub = getd("U", 8.0);
    BX = gets("bx", "O")[0]; BY = gets("by", "O")[0]; T2 = getd("t2", 0.0);
    setup_lattice();
    uint64_t seed = geti("seed", 1);
    seed_rng(seed);

    if (mode == "mf") {
        Params P; P.vc.assign(Ns * Ns, 0); P.vs.assign(Ns * Ns, 0);
        MFOpt o; o.kind = gets("kind", "af"); o.m = getd("m", 0.8); o.period = geti("period", 8); o.dir = geti("dir", 1); o.noise = getd("noise", 0.05);
        dbl emf; mf_orbitals(o, seed, P, emf);
        P.g = getd("g", -1.0);
        save_params(gets("out", "mf.bin"), P);
        printf("mf %s m %.3f period %d dir %d E_HF/site %.6f\n", o.kind.c_str(), o.m, o.period, o.dir, emf / Ns);
        return 0;
    }

    Params P;
    if (!load_params(gets("params", "mf.bin"), P)) { fprintf(stderr, "no params\n"); return 1; }
    int nw = geti("walkers", 64);
    vector<Walker> ws(nw);
    for (auto& w : ws) init_walker(P, w);

    if (mode == "eval") {
        int therm = geti("therm", 50), nsamp = geti("samples", 200), between = geti("between", 2);
        Stats st = measure(P, ws, between, nsamp, therm, false, nullptr, nullptr);
        printf("eval E/site %.8f err %.8f var %.6f n %ld total %.6f\n", st.mean / Ns, st.err / Ns, st.var, st.n, st.mean);
        return 0;
    }

    if (mode == "check") {
        // compare incremental log|psi| against full recomputation, and local energy hop ratios against full determinants
        vector<dbl> u;
        Walker& w = ws[0];
        for (int t = 0; t < 30; t++) for (int k = 0; k < Ns; k++) metropolis(P, w, u);
        dbl maxdiff = 0;
        for (int t = 0; t < 200; t++) {
            metropolis(P, w, u);
            dbl la_inc = w.logabs; int sg_inc = w.sign;
            Walker c = w;
            dbl la; int sg;
            det_full(P, c, la, sg);
            jastrow_fields(P, c);
            dbl full = la + c.jval;
            maxdiff = max(maxdiff, fabs(full - la_inc));
            if (sg != sg_inc) { printf("SIGN MISMATCH\n"); }
        }
        printf("incremental vs full max diff %.3e\n", maxdiff);
        return 0;
    }

    if (mode == "sr") {
        int steps = geti("steps", 50), therm = geti("therm", 40), nsamp = geti("samples", 8), between = geti("between", 1);
        dbl lr = getd("lr", 0.02), diag = getd("diag", 0.01);
        bool opt_orb = geti("orbitals", 1);
        bool opt_j = geti("jastrow", 1);
        string out = gets("out", "sr.bin");
        string ckpt = gets("ckpt", "ckpt.bin");
        vector<dbl> u;
        for (int t = 0; t < therm; t++) for (auto& w : ws) for (int k = 0; k < Ns; k++) metropolis(P, w, u);
        int np = 1 + 2 * npair + 2 * Nf * Ns;
        for (int step = 0; step < steps; step++) {
            vector<vector<dbl>> O; vector<dbl> El;
            // decorrelate
            for (int it = 0; it < nsamp; it++) {
                for (auto& w : ws) for (int b = 0; b < between; b++) for (int k = 0; k < Ns; k++) metropolis(P, w, u);
                for (auto& w : ws) {
                    dbl E; local_energy(P, w, E, nullptr, u);
                    vector<dbl> d; derivatives(P, w, d);
                    O.push_back(std::move(d)); El.push_back(E);
                }
            }
            int S = O.size();
            dbl Em = 0; for (dbl e : El) Em += e; Em /= S;
            dbl var = 0; for (dbl e : El) var += (e - Em) * (e - Em); var /= S;
            // mask parameters
            vector<char> active(np, 1);
            if (!opt_j) for (int a = 0; a < 1 + 2 * npair; a++) active[a] = 0;
            if (!opt_orb) for (int a = 1 + 2 * npair; a < np; a++) active[a] = 0;
            // center O
            vector<dbl> meanO(np, 0);
            for (int s = 0; s < S; s++) for (int a = 0; a < np; a++) meanO[a] += O[s][a];
            for (int a = 0; a < np; a++) meanO[a] /= S;
            for (int s = 0; s < S; s++) for (int a = 0; a < np; a++) O[s][a] = active[a] ? (O[s][a] - meanO[a]) : 0.0;
            // minSR: T = O O^T / S
            vector<dbl> Tm(S * S, 0);
            for (int i = 0; i < S; i++) for (int j = i; j < S; j++) {
                dbl acc = 0; const dbl* oi = O[i].data(); const dbl* oj = O[j].data();
                for (int a = 0; a < np; a++) acc += oi[a] * oj[a];
                Tm[i * S + j] = Tm[j * S + i] = acc / S;
            }
            for (int i = 0; i < S; i++) Tm[i * S + i] += diag;
            vector<dbl> f(S); for (int s = 0; s < S; s++) f[s] = -(El[s] - Em); // gradient descent on energy: dE = 2(<O E> - <O><E>), we use force = -(E-mean)
            vector<dbl> y;
            if (!solve(Tm, f, S, y)) { fprintf(stderr, "solve failed\n"); break; }
            vector<dbl> delta(np, 0);
            for (int s = 0; s < S; s++) { dbl ys = y[s] / S; for (int a = 0; a < np; a++) delta[a] += O[s][a] * ys; }
            vector<dbl> v; pack(P, v);
            // limit step
            dbl mx = 0; for (dbl dd : delta) mx = max(mx, fabs(dd));
            dbl scale = lr;
            if (mx * scale > 0.2) scale = 0.2 / mx;
            for (int a = 0; a < np; a++) v[a] += scale * delta[a];
            unpack(v, P);
            for (auto& w : ws) refresh(P, w);
            printf("step %d E/site %.8f stderr_naive %.8f var %.5f lr %.4f\n", step, Em / Ns, sqrt(var / S) / Ns, var / Ns, scale);
            fflush(stdout);
            if (step % 5 == 0 || step == steps - 1) { save_params(out, P); save_params(ckpt, P); }
        }
        save_params(out, P);
        return 0;
    }

    if (mode == "locdump") {
        vector<dbl> u;
        Walker& w = ws[0];
        for (int t = 0; t < 50; t++) for (int k = 0; k < Ns; k++) metropolis(P, w, u);
        int nconf = geti("nconf", 5);
        for (int c = 0; c < nconf; c++) {
            for (int t = 0; t < 5; t++) for (int k = 0; k < Ns; k++) metropolis(P, w, u);
            refresh(P, w);
            printf("CONF");
            for (int s = 0; s < 2; s++) for (int i = 0; i < Ns; i++) printf(" %d", (int)w.occ[s][i]);
            dbl E; local_energy(P, w, E, nullptr, u);
            printf(" ELOC %.12f\n", E);
            // forced hop ratios
            for (auto [a, b] : bonds) for (int s = 0; s < 2; s++) {
                int from=-1,to=-1;
                if (w.occ[s][a] && !w.occ[s][b]) { from=a; to=b; }
                else if (w.occ[s][b] && !w.occ[s][a]) { from=b; to=a; }
                else continue;
                int p = w.col[s][from];
                dbl r = det_ratio(P, w, s, p, to, u);
                dbl dj = jastrow_delta(P, w, s, from, to);
                printf("HOP %d %d %d ratio %.12f\n", s, from, to, r*exp(dj));
            }
        }
        return 0;
    }

    if (mode == "histdump") {
        vector<dbl> u;
        for (int t = 0; t < geti("therm", 300); t++) for (auto& w : ws) for (int k = 0; k < Ns; k++) metropolis(P, w, u);
        FILE* f = fopen(gets("out", "hist.txt").c_str(), "w");
        int nsamp = geti("samples", 1000);
        for (int it = 0; it < nsamp; it++) {
            for (int b = 0; b < geti("between", 2); b++) for (auto& w : ws) for (int k = 0; k < Ns; k++) metropolis(P, w, u);
            for (auto& w : ws) {
                for (int s = 0; s < 2; s++) for (int i = 0; i < Ns; i++) fprintf(f, "%d", (int)w.occ[s][i]);
                dbl E; local_energy(P, w, E, nullptr, u);
                fprintf(f, " %.10f\n", E);
            }
        }
        fclose(f);
        return 0;
    }

    if (mode == "lanczos") {
        vector<dbl> u;
        dbl alpha = getd("alpha", 0.0);
        int therm = geti("therm", 100), nsamp = geti("samples", 200), between = geti("between", 2);
        for (int t = 0; t < therm; t++) for (auto& w : ws) for (int k = 0; k < Ns; k++) metropolis_l(P, w, u, alpha);
        vector<dbl> es;
        for (int it = 0; it < nsamp; it++) {
            for (int b = 0; b < between; b++) for (auto& w : ws) for (int k = 0; k < Ns; k++) metropolis_l(P, w, u, alpha);
            for (auto& w : ws) { dbl E; local_energy_l(P, w, alpha, E, u); es.push_back(E); }
        }
        dbl mean = 0; for (dbl e : es) mean += e; mean /= es.size();
        int nb = 40; int bl = es.size() / nb;
        vector<dbl> bm(nb, 0);
        for (int b = 0; b < nb; b++) { for (int i = 0; i < bl; i++) bm[b] += es[b * bl + i]; bm[b] /= bl; }
        dbl mm = 0; for (dbl x : bm) mm += x; mm /= nb;
        dbl bvar = 0; for (dbl x : bm) bvar += (x - mm) * (x - mm); bvar /= (nb - 1);
        printf("lanczos alpha %.5f E/site %.8f err %.8f n %ld\n", alpha, mean / Ns, sqrt(bvar / nb) / Ns, (long)es.size());
        return 0;
    }
    fprintf(stderr, "modes: mf eval check sr\n");
    return 1;
}
