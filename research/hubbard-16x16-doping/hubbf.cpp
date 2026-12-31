// VMC engine for Hubbard states of the form
//   psi(x) = sign * exp(1/2 q w q + 1/2 s u s + 1/2 p v p) * det M(x)
// in the particle-hole picture on spin down: M has one row per up electron (tau = 0) and one per down hole
// (tau = 1), N = nup + nhole = L orbitals. q = n - 1, s = n_up - n_dn, p = q^2 (doublon or empty).
// A row depends on its site and its neighbours ("tensor backflow", contains the VarBench nearest-neighbour form):
//   row(tau, i) = W[tau][i][own, flag] + sum_d W[tau][i][4 + 8 d + 4 own + state(nb(i, d))]
//   own: 1 on a doublon (tau 0) or an empty site (tau 1), 0 on a singly occupied one.
//   flag: any of the four nearest neighbours is empty (tau 0) / doubly occupied (tau 1).
// Site states: 0 empty, 1 up, 2 down, 3 both.
// Everything but refresh() runs in `real` (float for training, double for measuring).
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>
#include <omp.h>
typedef int64_t I;
extern "C" {
void scipy_cblas_sgemm64_(int, int, int, I, I, I, float, const float*, I, const float*, I, float, float*, I);
void scipy_cblas_dgemm64_(int, int, int, I, I, I, double, const double*, I, const double*, I, double, double*, I);
void scipy_dgetrf_64_(const I*, const I*, double*, const I*, I*, I*);
void scipy_dgetri_64_(const I*, double*, const I*, const I*, double*, const I*, I*);
void scipy_openblas_set_num_threads64_(int);
}
static inline void gemm(int ta, int tb, I m, I n, I k, float a, const float* A, I la, const float* B, I lb, float b, float* C, I lc) {
  scipy_cblas_sgemm64_(101, ta ? 112 : 111, tb ? 112 : 111, m, n, k, a, A, la, B, lb, b, C, lc); }
static inline void gemm(int ta, int tb, I m, I n, I k, double a, const double* A, I la, const double* B, I lb, double b, double* C, I lc) {
  scipy_cblas_dgemm64_(101, ta ? 112 : 111, tb ? 112 : 111, m, n, k, a, A, la, B, lb, b, C, lc); }

struct Rng {
  uint64_t s[4];
  static uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
  uint64_t next() { uint64_t a = rotl(s[1] * 5, 7) * 9, t = s[1] << 17; s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45); return a; }
  double uni() { return (next() >> 11) * 0x1.0p-53; }
  int below(int n) { return (int)(((__uint128_t)next() * (uint64_t)n) >> 64); }
  void seed(uint64_t x) { for (int i = 0; i < 4; i++) { x += 0x9e3779b97f4a7c15ULL; uint64_t z = x; z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL; z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL; s[i] = z ^ (z >> 31); } }
};

static const int PMAX = 96;
struct Lat {
  int L, N, K, E;                       // sites, orbitals, backflow neighbours, vectors per row
  std::vector<int> nn, nb;              // hopping neighbours (L x 4), backflow neighbours (L x K; first 4 = nn set)
  std::vector<std::vector<std::pair<int, int>>> rnb;   // rnb[i] = (site j, slot d) with nb[j][d] = i
  double U;
};
template <class R> struct Model {
  Lat g; const R* W; const double *w, *u, *v;
  const R* vec(int t, int i, int e) const { return W + ((size_t)(t * g.L + i) * g.E + e) * g.N; }
};
static inline int up(int s) { return s & 1; }
static inline int dn(int s) { return (s >> 1) & 1; }
static inline int present(int t, int s) { return t ? !dn(s) : up(s); }
static inline int own(int t, int s) { return t ? s == 0 : s == 3; }
static inline int Q(int s) { return up(s) + dn(s) - 1; }
static inline int Sz(int s) { return up(s) - dn(s); }
static inline int Pd(int s) { return s == 0 || s == 3; }

template <class R> struct Move {        // proposed change of the states of two sites
  int p; int k[PMAX]; bool full[PMAX]; std::vector<R> D; double Sm[PMAX * PMAX]; double det, dj; int a, b, na, nb;
  int newrow[4][3]; int nnew;           // (tau, site, k) of the rows that sit on a or b afterwards
};
template <class R> struct Chain {
  const Model<R>* m; int L, N; std::vector<int8_t> s; std::vector<int> row;   // row[t*L+i] = k or -1
  std::vector<int> rt, ri; std::vector<R> B, BK, A, X; std::vector<double> fq, fs, fp, M; std::vector<I> piv; std::vector<double> work;
  double ld, lj; int sg; Rng r; long acc = 0, prop = 0; Move<R> mv;
  void init(const Model<R>* m_) {
    m = m_; L = m->g.L; N = m->g.N; s.assign(L, 0); row.assign(2 * L, -1); rt.assign(N, 0); ri.assign(N, 0);
    B.assign((size_t)N * N, 0); BK.assign((size_t)PMAX * N, 0); A.assign((size_t)PMAX * N, 0); X.assign((size_t)PMAX * N, 0);
    fq.assign(L, 0); fs = fq; fp = fq; mv.D.assign((size_t)PMAX * N, 0); piv.resize(N); }
  int flag(int t, int i, const int8_t* st) const { const int* n = &m->g.nn[4 * i]; int want = t ? 3 : 0; return st[n[0]] == want || st[n[1]] == want || st[n[2]] == want || st[n[3]] == want; }
  template <class T> void fullrow(int t, int i, const int8_t* st, T* out) const {
    const Lat& g = m->g; int o = own(t, st[i]); const R* a = m->vec(t, i, 2 * o + flag(t, i, st)); for (int k = 0; k < N; k++) out[k] = a[k];
    for (int d = 0; d < g.K; d++) { const R* b = m->vec(t, i, 4 + 8 * d + 4 * o + st[g.nb[i * g.K + d]]);
      #pragma omp simd
      for (int k = 0; k < N; k++) out[k] += b[k]; } }
  bool refresh() {                      // canonical row order: up electrons by site, then holes by site
    int k = 0; if (M.empty()) M.resize((size_t)N * N);
    std::fill(row.begin(), row.end(), -1);
    for (int t = 0; t < 2; t++) for (int i = 0; i < L; i++) if (present(t, s[i])) { if (k >= N) return false; row[t * L + i] = k; rt[k] = t; ri[k] = i; fullrow(t, i, s.data(), &M[(size_t)k * N]); k++; }
    if (k != N) return false;
    I n = N, info; scipy_dgetrf_64_(&n, &n, M.data(), &n, piv.data(), &info); if (info) return false;
    ld = 0; sg = 1; for (int i = 0; i < N; i++) { double d = M[(size_t)i * N + i]; ld += log(fabs(d)); if (d < 0) sg = -sg; if (piv[i] != i + 1) sg = -sg; }
    if (work.empty()) work.resize(64 * (size_t)N); I lw = work.size(); scipy_dgetri_64_(&n, M.data(), &n, piv.data(), work.data(), &lw, &info); if (info) return false;
    // LAPACK saw M^T (row major k,m = column major m,k): its inverse in column major [k + m*N] is (M^T)^-1[k][m] = Minv[m][k]
    for (int k2 = 0; k2 < N; k2++) for (int q = 0; q < N; q++) B[(size_t)k2 * N + q] = (R)M[(size_t)q * N + k2];
    lj = 0; for (int i = 0; i < L; i++) { double a = 0, b = 0, c = 0; const double *w = m->w + (size_t)i * L, *u = m->u + (size_t)i * L, *v = m->v + (size_t)i * L;
      for (int j = 0; j < L; j++) { a += w[j] * Q(s[j]); b += u[j] * Sz(s[j]); c += v[j] * Pd(s[j]); }
      fq[i] = a; fs[i] = b; fp[i] = c; lj += 0.5 * (a * Q(s[i]) + b * Sz(s[i]) + c * Pd(s[i])); }
    return true; }
  int holesign() const { int p = 0; for (int i = 0; i < L; i++) if (!dn(s[i])) p += i; return p & 1 ? -1 : 1; }
  static R dot(const R* a, const R* b, int n) { R z = 0;
    #pragma omp simd reduction(+ : z)
    for (int i = 0; i < n; i++) z += a[i] * b[i]; return z; }
  // rows, determinant ratio and Jastrow change when sites a, b take the states na, nb (rows keep their index k)
  double prepare(int a, int b, int na, int nb) {
    const Lat& g = m->g; Move<R>& v = mv; v.a = a; v.b = b; v.na = na; v.nb = nb; v.p = 0; v.nnew = 0;
    int oa = s[a], ob = s[b]; int8_t* st = s.data();
    int cand[PMAX * 2], nc = 0, oldflag[PMAX * 2][2];
    for (int e = 0; e < 2; e++) for (auto& x : g.rnb[e ? b : a]) { int j = x.first; if (j == a || j == b) continue; bool seen = false; for (int c = 0; c < nc; c++) if (cand[c] == j) { seen = true; break; }
        if (!seen) { oldflag[nc][0] = flag(0, j, st); oldflag[nc][1] = flag(1, j, st); cand[nc++] = j; } }
    st[a] = na; st[b] = nb;
    for (int t = 0; t < 2; t++) { int ka = present(t, oa) ? row[t * L + a] : -1, kb = present(t, ob) ? row[t * L + b] : -1; int pa = present(t, na), pb = present(t, nb);
      if (pa + pb != (ka >= 0) + (kb >= 0)) { fprintf(stderr, "bad move\n"); abort(); }
      int ra = -1, rb = -1; if (pa && pb) { ra = ka; rb = kb; } else if (pa) ra = ka >= 0 ? ka : kb; else if (pb) rb = kb >= 0 ? kb : ka;
      if (ra >= 0) { v.k[v.p] = ra; v.full[v.p] = true; fullrow(t, a, st, &v.D[(size_t)v.p * N]); v.p++; int z[3] = {t, a, ra}; memcpy(v.newrow[v.nnew++], z, sizeof z); }
      if (rb >= 0) { v.k[v.p] = rb; v.full[v.p] = true; fullrow(t, b, st, &v.D[(size_t)v.p * N]); v.p++; int z[3] = {t, b, rb}; memcpy(v.newrow[v.nnew++], z, sizeof z); } }
    for (int c = 0; c < nc; c++) { int j = cand[c]; const int* bn = &g.nb[j * g.K]; for (int t = 0; t < 2; t++) { int k = row[t * L + j]; if (k < 0) continue; int o = own(t, st[j]); R* D = &v.D[(size_t)v.p * N]; bool first = true;
        auto add = [&](const R* x, const R* y) { if (first) {
              #pragma omp simd
              for (int q = 0; q < N; q++) D[q] = x[q] - y[q]; } else {
              #pragma omp simd
              for (int q = 0; q < N; q++) D[q] += x[q] - y[q]; } first = false; };
        for (int d = 0; d < g.K; d++) { int e0, e1; if (bn[d] == a) { e0 = oa; e1 = na; } else if (bn[d] == b) { e0 = ob; e1 = nb; } else continue; if (e0 != e1) add(m->vec(t, j, 4 + 8 * d + 4 * o + e1), m->vec(t, j, 4 + 8 * d + 4 * o + e0)); }
        int f = flag(t, j, st); if (f != oldflag[c][t]) add(m->vec(t, j, 2 * o + f), m->vec(t, j, 2 * o + 1 - f));
        if (!first) { v.k[v.p] = k; v.full[v.p] = false; v.p++; if (v.p >= PMAX) abort(); } } }
    st[a] = oa; st[b] = ob;
    int p = v.p; double T[PMAX * PMAX];
    for (int x = 0; x < p; x++) for (int y = 0; y < p; y++) T[x * p + y] = v.Sm[x * p + y] = dot(&v.D[(size_t)x * N], &B[(size_t)v.k[y] * N], N) + (!v.full[x] && x == y ? 1.0 : 0.0);
    double det = 1; for (int c = 0; c < p; c++) { int q = c; double mx = fabs(T[c * p + c]); for (int x = c + 1; x < p; x++) if (fabs(T[x * p + c]) > mx) { mx = fabs(T[x * p + c]); q = x; } if (mx == 0) { det = 0; break; }
      if (q != c) { det = -det; for (int y = c; y < p; y++) std::swap(T[c * p + y], T[q * p + y]); } det *= T[c * p + c]; double id = 1 / T[c * p + c];
      for (int x = c + 1; x < p; x++) { double f = T[x * p + c] * id; if (f != 0) for (int y = c + 1; y < p; y++) T[x * p + y] -= f * T[c * p + y]; } }
    v.det = det;
    auto quad = [&](const double* w, const double* f, int xa, int xb) { return xa * f[a] + xb * f[b] + 0.5 * (xa * xa * w[(size_t)a * L + a] + xb * xb * w[(size_t)b * L + b]) + xa * xb * w[(size_t)a * L + b]; };
    v.dj = quad(m->w, fq.data(), Q(na) - Q(oa), Q(nb) - Q(ob)) + quad(m->u, fs.data(), Sz(na) - Sz(oa), Sz(nb) - Sz(ob)) + quad(m->v, fp.data(), Pd(na) - Pd(oa), Pd(nb) - Pd(ob));
    return det * exp(v.dj); }
  void accept() {
    Move<R>& v = mv; int p = v.p; double S[PMAX * PMAX], Si[PMAX * PMAX]; memcpy(S, v.Sm, sizeof(double) * p * p);
    for (int x = 0; x < p; x++) for (int y = 0; y < p; y++) Si[x * p + y] = x == y;
    for (int c = 0; c < p; c++) { int q = c; for (int x = c + 1; x < p; x++) if (fabs(S[x * p + c]) > fabs(S[q * p + c])) q = x; if (q != c) for (int y = 0; y < p; y++) { std::swap(S[c * p + y], S[q * p + y]); std::swap(Si[c * p + y], Si[q * p + y]); }
      double id = 1 / S[c * p + c]; for (int y = 0; y < p; y++) { S[c * p + y] *= id; Si[c * p + y] *= id; }
      for (int x = 0; x < p; x++) if (x != c) { double f = S[x * p + c]; if (f != 0) for (int y = 0; y < p; y++) { S[x * p + y] -= f * S[c * p + y]; Si[x * p + y] -= f * Si[c * p + y]; } } }
    gemm(0, 1, p, N, N, (R)1, v.D.data(), N, B.data(), N, (R)0, A.data(), N);
    for (int x = 0; x < p; x++) { if (v.full[x]) A[(size_t)x * N + v.k[x]] -= 1; memcpy(&BK[(size_t)x * N], &B[(size_t)v.k[x] * N], sizeof(R) * N); }
    R Sr[PMAX * PMAX]; for (int x = 0; x < p * p; x++) Sr[x] = (R)Si[x];
    gemm(0, 0, p, N, p, (R)1, Sr, p, A.data(), N, (R)0, X.data(), N);
    gemm(1, 0, N, N, p, (R)-1, X.data(), N, BK.data(), N, (R)1, B.data(), N);
    ld += log(fabs(v.det)); if (v.det < 0) sg = -sg; lj += v.dj;
    int a = v.a, b = v.b; auto upd = [&](const double* w, double* f, int xa, int xb) { if (xa) for (int j = 0; j < L; j++) f[j] += xa * w[(size_t)a * L + j]; if (xb) for (int j = 0; j < L; j++) f[j] += xb * w[(size_t)b * L + j]; };
    upd(m->w, fq.data(), Q(v.na) - Q(s[a]), Q(v.nb) - Q(s[b])); upd(m->u, fs.data(), Sz(v.na) - Sz(s[a]), Sz(v.nb) - Sz(s[b])); upd(m->v, fp.data(), Pd(v.na) - Pd(s[a]), Pd(v.nb) - Pd(s[b]));
    for (int t = 0; t < 2; t++) row[t * L + a] = row[t * L + b] = -1;
    for (int x = 0; x < v.nnew; x++) { int* z = v.newrow[x]; row[z[0] * L + z[1]] = z[2]; rt[z[2]] = z[0]; ri[z[2]] = z[1]; }
    s[a] = v.na; s[b] = v.nb; }
  void sweep(double pnn, double pany) {
    const Lat& g = m->g;
    for (int z = 0; z < L; z++) { double c = r.uni(); int a = r.below(L), b, na, nb;
      if (c < pnn + pany) { b = c < pnn ? g.nn[4 * a + r.below(4)] : (a + 1 + r.below(L - 1)) % L; na = s[b]; nb = s[a]; if (na == nb) continue; }
      else { b = g.nn[4 * a + r.below(4)]; int bit = 1 + r.below(2); if (!((s[a] ^ s[b]) & bit)) continue; na = s[a] ^ bit; nb = s[b] ^ bit; }
      prop++; double x = prepare(a, b, na, nb); if (r.uni() < x * x) { accept(); acc++; } } }
  double eloc() {                       // kinetic part: up electrons -1, down holes +1, in place row ratios
    const Lat& g = m->g; double e = 0; for (int i = 0; i < L; i++) if (s[i] == 3) e += g.U;
    for (int i = 0; i < L; i++) for (int d = 0; d < 4; d++) { int j = g.nn[4 * i + d]; for (int bit = 1; bit <= 2; bit++) if ((s[i] & bit) && !(s[j] & bit)) { double x = prepare(i, j, s[i] ^ bit, s[j] ^ bit); e += bit == 1 ? -x : x; } }
    return e; }
};

static Lat makelat(int L, int K, const int* nn, const int* nb, double U) {
  Lat g; g.L = L; g.N = L; g.K = K; g.E = 4 + 8 * K; g.U = U; g.nn.assign(nn, nn + 4 * L); g.nb.assign(nb, nb + (size_t)K * L); g.rnb.resize(L);
  for (int j = 0; j < L; j++) for (int d = 0; d < K; d++) g.rnb[nb[j * K + d]].push_back({j, d}); return g; }

template <class R> int run_(int L, int N, int K, const int* nn, const int* nb, double U, const R* W, const double* w, const double* u, const double* v,
    int nc, int8_t* conf, uint64_t* rng, int seeded, int burn, int ns, int thin, double pnn, double pany, int every, int8_t* oc, double* oe, double* ol, double* info) {
  Model<R> m; m.g = makelat(L, K, nn, nb, U); m.g.N = N; m.W = W; m.w = w; m.u = u; m.v = v; scipy_openblas_set_num_threads64_(1);
  int bad = 0; double worst = 0; long A = 0, P = 0;
  #pragma omp parallel reduction(+ : bad, A, P) reduction(max : worst)
  { Chain<R> c; c.init(&m);
    #pragma omp for schedule(dynamic, 1)
    for (int z = 0; z < nc; z++) { memcpy(c.s.data(), conf + (size_t)z * L, L); if (seeded) memcpy(c.r.s, rng + 4 * z, 32); else c.r.seed(rng[4 * z]); c.acc = c.prop = 0;
      if (!c.refresh()) { bad++; continue; }
      int t = 0; auto step = [&]() { c.sweep(pnn, pany); if (++t % every == 0) { double o = c.ld + c.lj; int os = c.sg; (void)os; if (!c.refresh()) { bad++; return; } worst = std::max(worst, fabs(o - c.ld - c.lj)); } };
      for (int b = 0; b < burn; b++) step();
      for (int q = 0; q < ns; q++) { for (int b = 0; b < thin; b++) step(); size_t o = (size_t)q * nc + z; if (oc) memcpy(oc + o * L, c.s.data(), L); if (oe) oe[o] = c.eloc(); if (ol) ol[o] = c.ld + c.lj; }
      memcpy(conf + (size_t)z * L, c.s.data(), L); memcpy(rng + 4 * z, c.r.s, 32); A += c.acc; P += c.prop; } }
  info[0] = P ? (double)A / P : 0; info[1] = worst; info[2] = bad; return bad; }
template <class R> int eval_(int L, int N, int K, const int* nn, const int* nb, double U, const R* W, const double* w, const double* u, const double* v,
    int n, const int8_t* conf, double* oe, double* ol, int* osg, float* G) {   // energies, log|psi|, sign, inverse columns G[n][k][N]
  Model<R> m; m.g = makelat(L, K, nn, nb, U); m.g.N = N; m.W = W; m.w = w; m.u = u; m.v = v; scipy_openblas_set_num_threads64_(1); int bad = 0;
  #pragma omp parallel reduction(+ : bad)
  { Chain<R> c; c.init(&m);
    #pragma omp for schedule(dynamic, 1)
    for (int z = 0; z < n; z++) { memcpy(c.s.data(), conf + (size_t)z * L, L); if (!c.refresh()) { bad++; if (ol) ol[z] = -INFINITY; if (osg) osg[z] = 0; if (oe) oe[z] = NAN; continue; }
      if (oe) oe[z] = c.eloc(); if (ol) ol[z] = c.ld + c.lj; if (osg) osg[z] = c.sg * c.holesign(); if (G) for (size_t q = 0; q < (size_t)N * N; q++) G[(size_t)z * N * N + q] = (float)c.B[q]; } }
  return bad; }

// ---- gradients. G[n][k][N]: d log psi / d row k (canonical order). ----
struct Feat { int L, K, E; const int *nn, *nb;
  int flag(int t, int i, const int8_t* st) const { const int* n = nn + 4 * i; int want = t ? 3 : 0; return st[n[0]] == want || st[n[1]] == want || st[n[2]] == want || st[n[3]] == want; }
  void idx(int t, int i, const int8_t* st, int* e) const { int o = own(t, st[i]); e[0] = 2 * o + flag(t, i, st); for (int d = 0; d < K; d++) e[1 + d] = 4 + 8 * d + 4 * o + st[nb[i * K + d]]; } };
static void rowindex(int L, const int8_t* st, int* row) { int k = 0; for (int t = 0; t < 2; t++) for (int i = 0; i < L; i++) row[t * L + i] = present(t, st[i]) ? k++ : -1; }

extern "C" {
int run_f(int L, int N, int K, const int* nn, const int* nb, double U, const float* W, const double* w, const double* u, const double* v, int nc, int8_t* conf, uint64_t* rng, int seeded, int burn, int ns, int thin, double pnn, double pany, int every, int8_t* oc, double* oe, double* ol, double* info) { return run_<float>(L, N, K, nn, nb, U, W, w, u, v, nc, conf, rng, seeded, burn, ns, thin, pnn, pany, every, oc, oe, ol, info); }
int run_d(int L, int N, int K, const int* nn, const int* nb, double U, const double* W, const double* w, const double* u, const double* v, int nc, int8_t* conf, uint64_t* rng, int seeded, int burn, int ns, int thin, double pnn, double pany, int every, int8_t* oc, double* oe, double* ol, double* info) { return run_<double>(L, N, K, nn, nb, U, W, w, u, v, nc, conf, rng, seeded, burn, ns, thin, pnn, pany, every, oc, oe, ol, info); }
int eval_f(int L, int N, int K, const int* nn, const int* nb, double U, const float* W, const double* w, const double* u, const double* v, int n, const int8_t* conf, double* oe, double* ol, int* osg, float* G) { return eval_<float>(L, N, K, nn, nb, U, W, w, u, v, n, conf, oe, ol, osg, G); }
int eval_d(int L, int N, int K, const int* nn, const int* nb, double U, const double* W, const double* w, const double* u, const double* v, int n, const int8_t* conf, double* oe, double* ol, int* osg, float* G) { return eval_<double>(L, N, K, nn, nb, U, W, w, u, v, n, conf, oe, ol, osg, G); }

// T += aW * <dW, dW'> + aZ * <dZ, dZ'>, with W = tensor(Z, c) + dW:  Z[2L][N], tensor vector e of (t, i) = c[t][i][e] * Z[t][site(e)]
void gram(int L, int N, int K, const int* nn, const int* nb, int n, const int8_t* conf, const float* G, const double* c, double aW, double aZ, double* T) {
  int E = 4 + 8 * K; Feat f{L, K, E, nn, nb}; scipy_openblas_set_num_threads64_(1);
  std::vector<int> rows((size_t)n * 2 * L); 
  #pragma omp parallel for
  for (int z = 0; z < n; z++) rowindex(L, conf + (size_t)z * L, &rows[(size_t)z * 2 * L]);
  #pragma omp parallel
  { std::vector<float> loc((size_t)n * n, 0), H((size_t)n * N), S((size_t)n * n); std::vector<int> id, e((size_t)n * (K + 1));
    #pragma omp for schedule(dynamic, 1)
    for (int ti = 0; ti < 2 * L; ti++) { int t = ti / L, i = ti % L;
      if (aW > 0) { id.clear(); for (int z = 0; z < n; z++) { int k = rows[(size_t)z * 2 * L + ti]; if (k < 0) continue; int q = id.size(); memcpy(&H[(size_t)q * N], G + ((size_t)z * N + k) * N, 4 * N); f.idx(t, i, conf + (size_t)z * L, &e[(size_t)q * (K + 1)]); id.push_back(z); }
        int q = id.size(); if (q) { gemm(0, 1, q, q, N, (float)aW, H.data(), N, H.data(), N, 0.f, S.data(), q);
          for (int x = 0; x < q; x++) for (int y = 0; y <= x; y++) { int same = 0; const int *ex = &e[(size_t)x * (K + 1)], *ey = &e[(size_t)y * (K + 1)]; for (int d = 0; d <= K; d++) same += ex[d] == ey[d]; if (same) loc[(size_t)id[x] * n + id[y]] += same * S[(size_t)x * q + y]; } } }
      if (aZ > 0) { std::fill(H.begin(), H.end(), 0.f); int ee[64];   // rows (t, j) that contain Z[t][i]: j = i and the j with nb[j][d] = i
        for (int z = 0; z < n; z++) { const int8_t* st = conf + (size_t)z * L; const int* rw = &rows[(size_t)z * 2 * L + t * L]; float* h = &H[(size_t)z * N];
          auto add = [&](int j, int slot) { int k = rw[j]; if (k < 0) return; int o = own(t, st[j]); int ev = slot < 0 ? 2 * o + f.flag(t, j, st) : 4 + 8 * slot + 4 * o + st[i]; float a = (float)c[((size_t)(t * L + j)) * E + ev]; if (a == 0) return; const float* g = G + ((size_t)z * N + k) * N;
            #pragma omp simd
            for (int q = 0; q < N; q++) h[q] += a * g[q]; };
          add(i, -1); for (int d = 0; d < K; d++) { int j = nb[i * K + d]; for (int d2 = 0; d2 < K; d2++) if (nb[j * K + d2] == i) { bool dup = false; for (int d3 = 0; d3 < d; d3++) if (nb[i * K + d3] == j) dup = true; if (!dup) add(j, d2); } } }
        (void)ee; gemm(0, 1, n, n, N, (float)aZ, H.data(), N, H.data(), N, 1.f, loc.data(), n); } }
    // both parts are symmetric; the W part filled only the lower triangle, the Z part both: read the lower one
    #pragma omp critical
    for (int x = 0; x < n; x++) for (int y = 0; y <= x; y++) T[(size_t)x * n + y] += loc[(size_t)x * n + y];
  }
  for (int x = 0; x < n; x++) for (int y = 0; y < x; y++) T[(size_t)y * n + x] = T[(size_t)x * n + y]; }

// gW[2L][E][N] = sum_z y[z] d log psi_z / dW
void vjp(int L, int N, int K, const int* nn, const int* nb, int n, const int8_t* conf, const float* G, const double* y, double* gW) {
  int E = 4 + 8 * K; Feat f{L, K, E, nn, nb}; std::vector<int> rows((size_t)n * 2 * L); memset(gW, 0, sizeof(double) * 2 * L * (size_t)E * N);
  #pragma omp parallel for
  for (int z = 0; z < n; z++) rowindex(L, conf + (size_t)z * L, &rows[(size_t)z * 2 * L]);
  #pragma omp parallel for schedule(dynamic, 1)
  for (int ti = 0; ti < 2 * L; ti++) { int e[64]; for (int z = 0; z < n; z++) { int k = rows[(size_t)z * 2 * L + ti]; if (k < 0) continue; f.idx(ti / L, ti % L, conf + (size_t)z * L, e); const float* g = G + ((size_t)z * N + k) * N; double a = y[z];
      for (int d = 0; d <= K; d++) { double* o = gW + ((size_t)ti * E + e[d]) * N;
        #pragma omp simd
        for (int q = 0; q < N; q++) o[q] += a * g[q]; } } } }
// out[z] = <d log psi_z / dW, D>, D[2L][E][N]
void jvp(int L, int N, int K, const int* nn, const int* nb, int n, const int8_t* conf, const float* G, const double* D, double* out) {
  int E = 4 + 8 * K; Feat f{L, K, E, nn, nb};
  #pragma omp parallel for schedule(dynamic, 4)
  for (int z = 0; z < n; z++) { std::vector<int> row(2 * L); int e[64]; const int8_t* st = conf + (size_t)z * L; rowindex(L, st, row.data()); double s = 0;
    for (int ti = 0; ti < 2 * L; ti++) { int k = row[ti]; if (k < 0) continue; f.idx(ti / L, ti % L, st, e); const float* g = G + ((size_t)z * N + k) * N; for (int d = 0; d <= K; d++) { const double* o = D + ((size_t)ti * E + e[d]) * N; double a = 0;
        #pragma omp simd reduction(+ : a)
        for (int q = 0; q < N; q++) a += o[q] * g[q]; s += a; } }
    out[z] = s; } }
// per sample coefficient gradients: out[n][2L][E] = Z[site(e)] . G for the active vectors
void coefgrad(int L, int N, int K, const int* nn, const int* nb, int n, const int8_t* conf, const float* G, const double* Z, float* out) {
  int E = 4 + 8 * K; Feat f{L, K, E, nn, nb}; memset(out, 0, sizeof(float) * (size_t)n * 2 * L * E);
  #pragma omp parallel for schedule(dynamic, 4)
  for (int z = 0; z < n; z++) { std::vector<int> row(2 * L); int e[64]; const int8_t* st = conf + (size_t)z * L; rowindex(L, st, row.data());
    for (int ti = 0; ti < 2 * L; ti++) { int k = row[ti]; if (k < 0) continue; int t = ti / L, i = ti % L; f.idx(t, i, st, e); const float* g = G + ((size_t)z * N + k) * N;
      for (int d = 0; d <= K; d++) { int j = d ? nb[i * K + d - 1] : i; const double* o = Z + ((size_t)t * L + j) * N; double a = 0;
        #pragma omp simd reduction(+ : a)
        for (int q = 0; q < N; q++) a += o[q] * g[q]; out[((size_t)z * 2 * L + ti) * E + e[d]] = (float)a; } } } }
// out[n][nf][per][L]: sum over sites i of a cell of q_i q_{i + r}; sh[i][r] = i + r
void paircorr(int L, int per, const int* cell, const int* sh, int n, int nf, const float* q, float scale, float* out) {
  #pragma omp parallel for schedule(dynamic, 4)
  for (int z = 0; z < n; z++) for (int f = 0; f < nf; f++) { const float* a = q + ((size_t)z * nf + f) * L; float* o = out + ((size_t)z * nf + f) * per * L; memset(o, 0, sizeof(float) * per * L);
      for (int i = 0; i < L; i++) { float b = a[i] * scale; if (b == 0) continue; float* p = o + (size_t)cell[i] * L; const int* t = sh + (size_t)i * L;
        #pragma omp simd
        for (int r = 0; r < L; r++) p[r] += b * a[t[r]]; } } }
void set_threads(int n) { scipy_openblas_set_num_threads64_(n); }
}
