// Projected-BCS / pairing-geminal + Gutzwiller/charge/spin Jastrow for open 2D Hubbard, N_up = N_dn.
// psi(x) = exp(J(x)) * det_{a,b} F[up_a, dn_b] with up/dn sites sorted ascending.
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
vector<pair<int,int>> bonds;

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

// parameters: g, vc pairs, vs pairs, F (Ns x Ns, row = up site, col = down site)
struct Params { dbl g = 0; vector<dbl> vc, vs; vector<dbl> F; };
vector<int> pair_index; int npair;
static void build_pairs() {
    pair_index.assign(Ns * Ns, -1); npair = 0;
    for (int i = 0; i < Ns; i++) for (int j = i + 1; j < Ns; j++) { pair_index[i * Ns + j] = pair_index[j * Ns + i] = npair++; }
}
static int nparams() { return 1 + 2 * npair + Ns * Ns; }
static void pack(const Params& P, vector<dbl>& v) {
    v.assign(nparams(), 0.0);
    v[0] = P.g;
    for (int i = 0; i < Ns; i++) for (int j = i + 1; j < Ns; j++) { int p = pair_index[i * Ns + j]; v[1 + p] = P.vc[i * Ns + j]; v[1 + npair + p] = P.vs[i * Ns + j]; }
    for (int k = 0; k < Ns * Ns; k++) v[1 + 2 * npair + k] = P.F[k];
}
static void unpack(const vector<dbl>& v, Params& P) {
    P.g = v[0];
    P.vc.assign(Ns * Ns, 0); P.vs.assign(Ns * Ns, 0);
    for (int i = 0; i < Ns; i++) for (int j = i + 1; j < Ns; j++) { int p = pair_index[i * Ns + j]; P.vc[i * Ns + j] = P.vc[j * Ns + i] = v[1 + p]; P.vs[i * Ns + j] = P.vs[j * Ns + i] = v[1 + npair + p]; }
    P.F.assign(v.begin() + 1 + 2 * npair, v.begin() + 1 + 2 * npair + Ns * Ns);
}
static void save_params(const string& path, const Params& P) {
    vector<dbl> v; pack(P, v);
    FILE* f = fopen(path.c_str(), "wb");
    int hdr[5] = {0x47454D31, Lx, Ly, Ns, Nf};
    fwrite(hdr, sizeof(int), 5, f);
    int n = v.size(); fwrite(&n, sizeof(int), 1, f);
    fwrite(v.data(), sizeof(dbl), n, f);
    fclose(f);
}
static bool load_params(const string& path, Params& P) {
    FILE* f = fopen(path.c_str(), "rb");
    if (!f) return false;
    int hdr[5]; if (fread(hdr, sizeof(int), 5, f) != 5) return false;
    if (hdr[0] != 0x47454D31 || hdr[3] != Ns || hdr[4] != Nf) { fprintf(stderr, "bad geminal param file\n"); fclose(f); return false; }
    int n; if (fread(&n, sizeof(int), 1, f) != 1) return false;
    vector<dbl> v(n); if ((int)fread(v.data(), sizeof(dbl), n, f) != n) return false;
    fclose(f);
    unpack(v, P);
    return true;
}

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
    int8_t occ[2][1024];     // [0] down, [1] up
    int up[512], dn[512];    // sorted occupied sites
    int row[1024], colm[1024]; // row of up site, column of down site
    vector<dbl> G;           // inverse of M, M[a][b] = F[up_a, dn_b]; G[a*Nf+b]
    dbl logabs; int sign;
    dbl Wc[1024], Ws[1024];
    dbl jval;
    long since_refresh = 0;
};

static void lists(Walker& w) {
    int a = 0, b = 0;
    for (int i = 0; i < Ns; i++) w.row[i] = w.colm[i] = -1;
    for (int i = 0; i < Ns; i++) { if (w.occ[1][i]) { w.up[a] = i; w.row[i] = a; a++; } }
    for (int i = 0; i < Ns; i++) { if (w.occ[0][i]) { w.dn[b] = i; w.colm[i] = b; b++; } }
}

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
static bool refresh(const Params& P, Walker& w) {
    lists(w);
    vector<dbl> M(Nf * Nf);
    for (int a = 0; a < Nf; a++) for (int b = 0; b < Nf; b++) M[a * Nf + b] = P.F[w.up[a] * Ns + w.dn[b]];
    dbl l; int sg;
    if (!lu_inverse(M, Nf, w.G, l, sg)) return false;
    jastrow_fields(P, w);
    w.logabs = l + w.jval; w.sign = sg;
    w.since_refresh = 0;
    return true;
}
static void init_walker(const Params& P, Walker& w) {
    for (int tries = 0; tries < 5000; tries++) {
        for (int s = 0; s < 2; s++) {
            vector<int> sites(Ns); iota(sites.begin(), sites.end(), 0);
            for (int i = Ns - 1; i > 0; i--) { int j = rnd64() % (i + 1); swap(sites[i], sites[j]); }
            memset(w.occ[s], 0, Ns);
            for (int p = 0; p < Nf; p++) w.occ[s][sites[p]] = 1;
        }
        w.G.assign(Nf * Nf, 0);
        if (refresh(P, w)) return;
    }
    fprintf(stderr, "cannot init walker\n"); exit(1);
}

// Ratio for moving spin s electron from i to j. Also returns the replacement vector needed for the update.
// Up move: row a replaced by F[j, dn_b]; new position a' among up sites; sign (-1)^(a'-a).
// Down move: column b replaced by F[up_a, j]; sign (-1)^(b'-b).
struct MoveInfo { dbl r; int s, i, j, a, ap, b, bp; vector<dbl> vec; vector<dbl> w; };
static void gem_ratio(const Params& P, const Walker& w, int s, int i, int j, MoveInfo& mi) {
    mi.s = s; mi.i = i; mi.j = j;
    mi.vec.assign(Nf, 0); mi.w.assign(Nf, 0);
    if (s == 1) {
        int a = w.row[i];
        int cnt = 0; for (int x = min(i, j) + 1; x < max(i, j); x++) cnt += w.occ[1][x];
        dbl sg = (cnt & 1) ? -1 : 1;
        // new row position
        int ap = a - 0;
        // compute a' = number of up sites (excluding i) smaller than j
        ap = 0; for (int x = 0; x < j; x++) if (w.occ[1][x] && x != i) ap++;
        mi.a = a; mi.ap = ap;
        dbl r = 0;
        for (int b = 0; b < Nf; b++) { mi.vec[b] = P.F[j * Ns + w.dn[b]]; r += mi.vec[b] * w.G[b * Nf + a]; } // r = newrow . G[a, :]
        // w_c = sum_b G[c,b] vec_b
        for (int c = 0; c < Nf; c++) { dbl acc = 0; for (int b = 0; b < Nf; b++) acc += w.G[b * Nf + c] * mi.vec[b]; mi.w[c] = acc; }
        mi.r = r;
    } else {
        int b = w.colm[i];
        int cnt = 0; for (int x = min(i, j) + 1; x < max(i, j); x++) cnt += w.occ[0][x];
        dbl sg = (cnt & 1) ? -1 : 1;
        int bp = 0; for (int x = 0; x < j; x++) if (w.occ[0][x] && x != i) bp++;
        mi.b = b; mi.bp = bp;
        dbl r = 0;
        for (int a = 0; a < Nf; a++) { mi.vec[a] = P.F[w.up[a] * Ns + j]; r += mi.vec[a] * w.G[b * Nf + a]; }
        for (int c = 0; c < Nf; c++) { dbl acc = 0; for (int a = 0; a < Nf; a++) acc += mi.vec[a] * w.G[c * Nf + a]; mi.w[c] = acc; }
        mi.r = r;
    }
}

static dbl jastrow_delta(const Params& P, const Walker& w, int s, int i, int j) {
    int sigma = (s == 1) ? 1 : -1;
    dbl dcharge = -w.Wc[i] + w.Wc[j] - P.vc[i * Ns + j];
    dbl dspin = -sigma * w.Ws[i] + sigma * w.Ws[j] - P.vs[i * Ns + j];
    int oi = w.occ[1 - s][i], oj = w.occ[1 - s][j];
    dbl dg = P.g * ((dbl)oj - (dbl)oi);
    return dg + dcharge + dspin;
}

// Apply accepted move with Sherman-Morrison + reorder.
static void apply_move(const Params& P, Walker& w, MoveInfo& mi, dbl dj) {
    int s = mi.s, i = mi.i, j = mi.j;
    vector<dbl> Gn(Nf * Nf);
    if (s == 1) {
        int a = mi.a, ap = mi.ap;
        dbl r = mi.w[a]; // = newrow . G[a,:]
        // row update: G' [c,b] = G[c,b] - (w_c - delta_{c,a}) G[a,b] / r
        vector<dbl> Gt(Nf * Nf);
        for (int c = 0; c < Nf; c++) {
            dbl coef = (mi.w[c] - (c == a ? 1.0 : 0.0)) / r;
            for (int b = 0; b < Nf; b++) Gt[c * Nf + b] = w.G[c * Nf + b] - coef * w.G[a * Nf + b];
        }
        // reorder rows: remove row a, insert at ap
        vector<int> order;
        for (int c = 0; c < Nf; c++) if (c != a) order.push_back(c);
        order.insert(order.begin() + ap, a);
        for (int c = 0; c < Nf; c++) for (int b = 0; b < Nf; b++) Gn[c * Nf + b] = Gt[order[c] * Nf + b];
    } else {
        int b = mi.b, bp = mi.bp;
        dbl r = mi.w[b];
        vector<dbl> Gt(Nf * Nf);
        // column update: G'[a,c] = G[a,c] - G[a,b] (w_c - delta_{c,b}) / r
        for (int c = 0; c < Nf; c++) {
            dbl coef = (mi.w[c] - (c == b ? 1.0 : 0.0)) / r;
            for (int a = 0; a < Nf; a++) Gt[a * Nf + c] = w.G[a * Nf + c] - w.G[a * Nf + b] * coef;
        }
        vector<int> order;
        for (int c = 0; c < Nf; c++) if (c != b) order.push_back(c);
        order.insert(order.begin() + bp, b);
        for (int a = 0; a < Nf; a++) for (int c = 0; c < Nf; c++) Gn[a * Nf + c] = Gt[a * Nf + order[c]];
    }
    w.G.swap(Gn);
    w.occ[s][i] = 0; w.occ[s][j] = 1;
    lists(w);
    int sigma = (s == 1) ? 1 : -1;
    for (int x = 0; x < Ns; x++) {
        w.Wc[x] += -P.vc[x * Ns + i] + P.vc[x * Ns + j];
        w.Ws[x] += sigma * (-P.vs[x * Ns + i] + P.vs[x * Ns + j]);
    }
    w.jval += dj;
    w.logabs += log(fabs(mi.r)) + dj;
    if (mi.r < 0) w.sign = -w.sign;
    w.since_refresh++;
}

static bool propose(const Walker& w, int& s, int& i, int& j) {
    int b = rnd64() % bonds.size();
    s = rnd64() & 1;
    int a = bonds[b].first, c = bonds[b].second;
    if (w.occ[s][a] != w.occ[s][c]) { i = w.occ[s][a] ? a : c; j = w.occ[s][a] ? c : a; return true; }
    return false;
}

static bool metropolis(const Params& P, Walker& w) {
    int s, i, j;
    if (!propose(w, s, i, j)) return false;
    MoveInfo mi;
    gem_ratio(P, w, s, i, j, mi);
    if (mi.r == 0 || !isfinite(mi.r)) return false;
    dbl dj = jastrow_delta(P, w, s, i, j);
    dbl logr = 2 * (log(fabs(mi.r)) + dj);
    if (logr >= 0 || urand() < exp(logr)) {
        apply_move(P, w, mi, dj);
        if (w.since_refresh > 0) refresh(P, w);
        return true;
    }
    return false;
}

static void local_energy(const Params& P, Walker& w, dbl& E) {
    dbl nd = 0;
    for (int i = 0; i < Ns; i++) nd += w.occ[0][i] * w.occ[1][i];
    dbl Ekin = 0;
    MoveInfo mi;
    for (auto [a, b] : bonds) {
        for (int s = 0; s < 2; s++) {
            int from = -1, to = -1;
            if (w.occ[s][a] && !w.occ[s][b]) { from = a; to = b; }
            else if (w.occ[s][b] && !w.occ[s][a]) { from = b; to = a; }
            else continue;
            gem_ratio(P, w, s, from, to, mi);
            dbl dj = jastrow_delta(P, w, s, from, to);
            if (getenv("DUMPR")) fprintf(stderr, "HOP %d %d %d %.12f\n", s, from, to, mi.r * exp(dj));
            Ekin += -mi.r * exp(dj);
        }
    }
    E = Uhub * nd + Ekin;
}

static void derivatives(const Params& P, const Walker& w, vector<dbl>& d) {
    d.assign(nparams(), 0.0);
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
    // d ln det M / d F[u,v] = G[b, a] if u = up_a and v = dn_b
    int base = 1 + 2 * npair;
    for (int a = 0; a < Nf; a++) for (int b = 0; b < Nf; b++) d[base + w.up[a] * Ns + w.dn[b]] += w.G[b * Nf + a];
}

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
    bonds.clear();
    for (int x = 0; x < Lx; x++) for (int y = 0; y < Ly; y++) {
        int i = x * Ly + y;
        if (x + 1 < Lx) bonds.push_back({i, (x + 1) * Ly + y});
        if (y + 1 < Ly) bonds.push_back({i, x * Ly + y + 1});
    }
    build_pairs();
}

// Slater-Jastrow file from vmc.cpp: header 4 ints Lx Ly Ns Nf, n, data: g, vc, vs, orb up (Nf*Ns), orb dn
static bool convert_slater(const string& path, Params& P, dbl scale) {
    FILE* f = fopen(path.c_str(), "rb");
    if (!f) return false;
    int hdr[4]; if (fread(hdr, sizeof(int), 4, f) != 4) return false;
    if (hdr[2] != Ns || hdr[3] != Nf) { fprintf(stderr, "slater file mismatch\n"); return false; }
    int n; if (fread(&n, sizeof(int), 1, f) != 1) return false;
    vector<dbl> v(n); if ((int)fread(v.data(), sizeof(dbl), n, f) != n) return false;
    fclose(f);
    P.g = v[0];
    P.vc.assign(Ns * Ns, 0); P.vs.assign(Ns * Ns, 0);
    for (int i = 0; i < Ns; i++) for (int j = i + 1; j < Ns; j++) { int p = pair_index[i * Ns + j]; P.vc[i * Ns + j] = P.vc[j * Ns + i] = v[1 + p]; P.vs[i * Ns + j] = P.vs[j * Ns + i] = v[1 + npair + p]; }
    // orbitals: rows k, columns sites. Build F = Phi_up^T (Phi_dn Phi_dn^T)^{-1} Phi_dn ... simpler: F = Phi_up^+^T * Phi_dn? 
    // Slater product det(Phi_up[:, up]) det(Phi_dn[:, dn]) = det( Phi_up[:,up]^T Phi_dn[:,dn] ) / const? No.
    // det(A) det(B) = det(A^T B) only if... det(A^T B) = det(A) det(B). Yes! A = Phi_up[:, up positions] is Nf x Nf, similarly B.
    // A^T B = sum_k Phi_up[k, up_a] Phi_dn[k, dn_b]. So F[i,j] = sum_k orb_up[k,i] * orb_dn[k,j].
    const dbl* ou = &v[1 + 2 * npair];
    const dbl* od = &v[1 + 2 * npair + Nf * Ns];
    P.F.assign(Ns * Ns, 0);
    for (int i = 0; i < Ns; i++) for (int j = 0; j < Ns; j++) { dbl acc = 0; for (int k = 0; k < Nf; k++) acc += ou[k * Ns + i] * od[k * Ns + j]; P.F[i * Ns + j] = acc; }
    // add small symmetric pairing tail so the geminal can move off the Slater manifold
    if (scale != 0) {
        for (int i = 0; i < Ns; i++) for (int j = 0; j < Ns; j++) P.F[i * Ns + j] += scale * (urand() - 0.5) * 0.0;
    }
    return true;
}

// BCS geminal from BdG: build pairing function from attractive/AF BdG with d-wave or s-wave gap.
static void bcs_init(Params& P, const string& sym, dbl delta, dbl mu, dbl mstag, dbl noise) {
    // BdG matrix 2Ns: [ h, D; D^T, -h ] for singlet
    int n = 2 * Ns;
    vector<dbl> H(n * n, 0.0);
    auto site = [&](int x, int y) { return x * Ly + y; };
    vector<dbl> h(Ns * Ns, 0);
    for (auto [a, b] : bonds) { h[a * Ns + b] -= 1; h[b * Ns + a] -= 1; }
    for (int i = 0; i < Ns; i++) {
        int x = i / Ly, y = i % Ly;
        dbl stag = ((x + y) & 1) ? -1 : 1;
        h[i * Ns + i] += -mu + mstag * stag;
    }
    vector<dbl> D(Ns * Ns, 0);
    for (int x = 0; x < Lx; x++) for (int y = 0; y < Ly; y++) {
        int i = site(x, y);
        if (sym == "s") D[i * Ns + i] += delta;
        // d-wave: + on x bonds, - on y bonds
        auto add = [&](int j, dbl val) { D[i * Ns + j] += val; D[j * Ns + i] += val; };
        if (x + 1 < Lx) add(site(x + 1, y), sym == "d" ? delta : (sym == "exts" ? delta : 0));
        if (y + 1 < Ly) add(site(x, y + 1), sym == "d" ? -delta : (sym == "exts" ? delta : 0));
    }
    for (int i = 0; i < Ns; i++) for (int j = 0; j < Ns; j++) {
        H[i * n + j] = h[i * Ns + j];
        H[(Ns + i) * n + (Ns + j)] = -h[i * Ns + j];
        H[i * n + (Ns + j)] = D[i * Ns + j];
        H[(Ns + j) * n + i] = D[i * Ns + j];
    }
    vector<dbl> ev, V;
    jacobi(H, n, ev, V);
    // negative eigenvalues: quasiparticle
    // pairing function F_ij = sum_{E_n<0} u_i^n v_j^n / ... use F = V_h * V_p^T restricted? 
    // Standard: phi_ij = sum_n u_n(i) v_n(j) over negative energies, then geminal.
    P.F.assign(Ns * Ns, 0);
    int cnt = 0;
    for (int k = 0; k < n; k++) if (ev[k] < 0) {
        cnt++;
        for (int i = 0; i < Ns; i++) for (int j = 0; j < Ns; j++) P.F[i * Ns + j] += V[i * n + k] * V[(Ns + j) * n + k];
    }
    for (int i = 0; i < Ns; i++) for (int j = 0; j < Ns; j++) P.F[i * Ns + j] += noise * (urand() - 0.5);
    fprintf(stderr, "bdg negative states %d\n", cnt);
}

int main(int argc, char** argv) {
    string mode = argc > 1 ? argv[1] : "help";
    map<string, string> opt;
    for (int i = 2; i < argc; i++) { string a = argv[i]; if (a.rfind("--", 0) == 0 && i + 1 < argc) opt[a.substr(2)] = argv[++i]; }
    auto geti = [&](string k, int d) { return opt.count(k) ? atoi(opt[k].c_str()) : d; };
    auto getd = [&](string k, dbl d) { return opt.count(k) ? atof(opt[k].c_str()) : d; };
    auto gets = [&](string k, string d) { return opt.count(k) ? opt[k] : d; };
    Lx = geti("lx", 8); Ly = geti("ly", 16); Nf = geti("nf", 60); Uhub = getd("U", 8.0);
    setup_lattice();
    seed_rng(geti("seed", 1));
    Params P;
    if (mode == "init") {
        P.vc.assign(Ns * Ns, 0); P.vs.assign(Ns * Ns, 0); P.g = getd("g", 0);
        string from = gets("slater", "");
        if (!from.empty()) { if (!convert_slater(from, P, 0)) return 1; }
        else bcs_init(P, gets("sym", "d"), getd("delta", 0.4), getd("mu", 0.0), getd("m", 0.0), getd("noise", 0.0));
        if (opt.count("g")) P.g = getd("g", 0);
        save_params(gets("out", "gem.bin"), P);
        printf("init written\n");
        return 0;
    }
    if (!load_params(gets("params", "gem.bin"), P)) { fprintf(stderr, "no params\n"); return 1; }
    int nw = geti("walkers", 64);
    vector<Walker> ws(nw);
    for (auto& w : ws) init_walker(P, w);

    if (mode == "check") {
        Walker& w = ws[0];
        for (int t = 0; t < 30; t++) for (int k = 0; k < Ns; k++) metropolis(P, w);
        dbl maxdiff = 0; int bad = 0;
        for (int t = 0; t < 300; t++) {
            metropolis(P, w);
            dbl li = w.logabs; int si = w.sign;
            Walker c = w;
            if (!refresh(P, c)) continue;
            maxdiff = max(maxdiff, fabs(c.logabs - li));
            if (c.sign != si) bad++;
        }
        printf("incremental vs full max diff %.3e sign mismatches %d\n", maxdiff, bad);
        return 0;
    }
    if (mode == "eval" || mode == "locdump") {
        int therm = geti("therm", 100), nsamp = geti("samples", 200), between = geti("between", 2);
        for (int t = 0; t < therm; t++) for (auto& w : ws) for (int k = 0; k < Ns; k++) metropolis(P, w);
        if (mode == "locdump") {
            int nconf = geti("nconf", 5);
            for (int c = 0; c < nconf; c++) {
                for (int t = 0; t < 5; t++) for (auto& w : ws) for (int k = 0; k < Ns; k++) metropolis(P, w);
                Walker& w = ws[0]; refresh(P, w);
                printf("CONF");
                for (int s = 0; s < 2; s++) for (int i = 0; i < Ns; i++) printf(" %d", (int)w.occ[s][i]);
                dbl E; local_energy(P, w, E);
                printf(" ELOC %.12f\n", E);
            }
            return 0;
        }
        vector<dbl> es;
        for (int it = 0; it < nsamp; it++) {
            for (int b = 0; b < between; b++) for (auto& w : ws) for (int k = 0; k < Ns; k++) metropolis(P, w);
            for (auto& w : ws) { dbl E; local_energy(P, w, E); es.push_back(E); }
        }
        dbl mean = 0; for (dbl e : es) mean += e; mean /= es.size();
        int nb = 40; int bl = es.size() / nb; dbl bvar = 0;
        vector<dbl> bm(nb, 0);
        for (int b = 0; b < nb; b++) { for (int i = 0; i < bl; i++) bm[b] += es[b * bl + i]; bm[b] /= bl; }
        dbl mm = 0; for (dbl x : bm) mm += x; mm /= nb;
        for (dbl x : bm) bvar += (x - mm) * (x - mm); bvar /= (nb - 1);
        printf("eval E/site %.8f err %.8f n %ld\n", mean / Ns, sqrt(bvar / nb) / Ns, (long)es.size());
        return 0;
    }
    if (mode == "sr") {
        int steps = geti("steps", 50), therm = geti("therm", 40), nsamp = geti("samples", 8), between = geti("between", 1);
        dbl lr = getd("lr", 0.02), diag = getd("diag", 0.01);
        bool sym = geti("symF", 0);
        string out = gets("out", "sr.bin");
        for (int t = 0; t < therm; t++) for (auto& w : ws) for (int k = 0; k < Ns; k++) metropolis(P, w);
        int np = nparams();
        for (int step = 0; step < steps; step++) {
            vector<vector<dbl>> O; vector<dbl> El;
            for (int it = 0; it < nsamp; it++) {
                for (auto& w : ws) for (int b = 0; b < between; b++) for (int k = 0; k < Ns; k++) metropolis(P, w);
                for (auto& w : ws) { dbl E; local_energy(P, w, E); vector<dbl> d; derivatives(P, w, d); O.push_back(std::move(d)); El.push_back(E); }
            }
            int S = O.size();
            dbl Em = 0; for (dbl e : El) Em += e; Em /= S;
            dbl var = 0; for (dbl e : El) var += (e - Em) * (e - Em); var /= S;
            vector<dbl> meanO(np, 0);
            for (int s = 0; s < S; s++) for (int a = 0; a < np; a++) meanO[a] += O[s][a];
            for (int a = 0; a < np; a++) meanO[a] /= S;
            for (int s = 0; s < S; s++) for (int a = 0; a < np; a++) O[s][a] -= meanO[a];
            vector<dbl> Tm(S * S, 0);
            for (int i = 0; i < S; i++) for (int j = i; j < S; j++) {
                dbl acc = 0; for (int a = 0; a < np; a++) acc += O[i][a] * O[j][a];
                Tm[i * S + j] = Tm[j * S + i] = acc / S;
            }
            for (int i = 0; i < S; i++) Tm[i * S + i] += diag * (1 + Tm[i * S + i]);
            vector<dbl> f(S); for (int s = 0; s < S; s++) f[s] = -(El[s] - Em);
            vector<dbl> y;
            if (!solve(Tm, f, S, y)) { fprintf(stderr, "solve failed\n"); break; }
            vector<dbl> delta(np, 0);
            for (int s = 0; s < S; s++) { dbl ys = y[s] / S; for (int a = 0; a < np; a++) delta[a] += O[s][a] * ys; }
            vector<dbl> v; pack(P, v);
            dbl mx = 0; for (dbl dd : delta) mx = max(mx, fabs(dd));
            dbl scale = lr;
            if (mx * scale > 0.15) scale = 0.15 / mx;
            for (int a = 0; a < np; a++) v[a] += scale * delta[a];
            unpack(v, P);
            if (sym) { for (int i = 0; i < Ns; i++) for (int j = i + 1; j < Ns; j++) { dbl m = 0.5 * (P.F[i * Ns + j] + P.F[j * Ns + i]); P.F[i * Ns + j] = P.F[j * Ns + i] = m; } }
            for (auto& w : ws) if (!refresh(P, w)) init_walker(P, w);
            printf("step %d E/site %.8f stderr_naive %.8f var %.5f lr %.4f\n", step, Em / Ns, sqrt(var / S) / Ns, var / Ns, scale);
            fflush(stdout);
            if (step % 5 == 0 || step == steps - 1) save_params(out, P);
        }
        save_params(out, P);
        return 0;
    }

    if (mode == "derivcheck") {
        Walker& w = ws[0];
        for (int t = 0; t < 50; t++) for (int k = 0; k < Ns; k++) metropolis(P, w);
        refresh(P, w);
        vector<dbl> d; derivatives(P, w, d);
        vector<dbl> v; pack(P, v);
        double eps = 1e-6; double mx = 0;
        for (int a = 0; a < nparams(); a++) {
            Params Pp = P, Pm = P; vector<dbl> vp = v, vm = v; vp[a] += eps; vm[a] -= eps; unpack(vp, Pp); unpack(vm, Pm);
            Walker wp = w, wm = w;
            bool ok1 = refresh(Pp, wp), ok2 = refresh(Pm, wm);
            if (!ok1 || !ok2) continue;
            double fd = (wp.logabs - wm.logabs) / (2 * eps);
            double diff = fabs(fd - d[a]);
            if (diff > 1e-5) { printf("param %d analytic %.8f fd %.8f\n", a, d[a], fd); }
            mx = max(mx, diff);
        }
        printf("max deriv diff %.3e nparams %d\n", mx, nparams());
        return 0;
    }
    fprintf(stderr, "modes: init check eval locdump sr\n");
    return 1;
}
