// Sum of versions of one projected pair state times a second-order factor of the sum's own local energy.
//   Psi(x) = sum_g phi(x o g),  (x o g)_i = x_{g(i)},  phi(x) = spin amplitude of the pair state
// Local values of the sum: E = sum p_g E_g,  W = sum p_g (W_g + E_g^2) - E^2,  p_g = phi_g / Psi;  R = (sum phi_g^2 R_g / sum phi_g^2) (sum |phi_g| / Psi)^2 grows without bound where Psi vanishes.
// Factor: F2 of fast.cpp and pair.cpp (copied from research/lattice-energy-factor/second, commit 60ea2a54).
// Used by the official verifier as  --state c:libsum.so --params state.bin   (doubles: N, bonds, t, m, q, s, w, k, f[N*N], bonds (i, j, J), number of versions, versions[ng*N]); and by sum2.py for sampling.
#define qmbl_init one_init
#define logpsi one_logpsi
#include "fast.cpp"
#undef qmbl_init
#undef logpsi
static int ng; static vector<char> flip; static vector<double> fT; static Lat LT;      // flip[v]: version v also turns every spin over, which is the same as f(i, j) -> f(j, i).  Its row of the input holds -1 - g(i)
static vector<int> G, Gi;      // G[g][i] = g(i): site i of version g reads spin g(i);  Gi: its inverse
static void versions(int n, const int *g) { if (n > 64) std::abort(); ng = n; G.assign(g, g + size_t(n) * N); flip.assign(n, 0); for (int v = 0; v < n; v++) if (G[size_t(v) * N] < 0) { flip[v] = 1; for (int i = 0; i < N; i++) G[size_t(v) * N + i] = -1 - G[size_t(v) * N + i]; } fT.resize(size_t(N) * N); for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) fT[size_t(i) * N + j] = f[size_t(j) * N + i]; LT = L; LT.f = fT.data(); Gi.resize(G.size()); for (int v = 0; v < n; v++) for (int i = 0; i < N; i++) Gi[size_t(v) * N + G[size_t(v) * N + i]] = i; }
static inline int at(int v, int s) { return Gi[size_t(v) * N + s]; }
struct Sum { double lg; int sg; Obs2 o; };      // log|Psi|, sign, local values
struct Many {
  vector<State> S; vector<int> X; vector<Obs2> o; Many(int k = ng) : S(k, State(L)), X(N), o(k) {}
  static void rebuild(State &T, int v, const int *x) { vector<int> y(N); int odd = 0; for (int s = 0; s < N; s++) { y[at(v, s)] = x[s]; if (x[s] > 0) odd ^= at(v, s) & 1; } if (flip[v]) { static thread_local std::unique_ptr<State> Z; if (!Z || Z->N != N) Z.reset(new State(LT)); Z->set(y.data()); T.assign(*Z); } else T.set(y.data()); if (odd) T.sg = -T.sg; }
  void one(int v, const int *x) { rebuild(S[v], v, x); }
  void set(const int *x) { X.assign(x, x + N); for (int v = 0; v < ng; v++) one(v, x); }
  double top() const { double m = -INFINITY; for (auto &s : S) m = std::max(m, s.lg); return m; }
  static Sum join(const vector<State> &S, const vector<Obs2> &o) { double l[64], g[64]; for (int v = 0; v < ng; v++) { l[v] = S[v].lg; g[v] = S[v].sg; } return join(l, g, o.data()); }
  static Sum join(const double *l, const double *g, const Obs2 *o) { double m = *std::max_element(l, l + ng), z = 0, u = 0, w = 0, e = 0, r = 0, h = 0; for (int v = 0; v < ng; v++) { double a = g[v] * std::exp(l[v] - m); z += a; u += std::fabs(a); w += a * a; e += a * o[v].E; r += a * a * o[v].R; h += a * (o[v].W + o[v].E * o[v].E); }
    e /= z; h /= z; return Sum{m + std::log(std::fabs(z)), z < 0 ? -1 : 1, Obs2{e, r / w * (u / z) * (u / z), h - e * e}}; }
  Sum see() { for (int v = 0; v < ng; v++) o[v] = observe(S[v]); return join(S, o); }
  // Psi(exchanged) / Psi, and optionally the first-order local values there
  double ratio(int i, int j, Obs *first = nullptr) const { double m = top(), z = 0, zz = 0, u = 0, w = 0, e = 0, r = 0; for (int v = 0; v < ng; v++) { int p = at(v, i), q = at(v, j); double a = S[v].sg * std::exp(S[v].lg - m), b = a * S[v].ratio(p, q); z += a; zz += b; if (first) { Obs f = S[v].elx(p, q); u += std::fabs(b); w += b * b; e += b * f.E; r += b * b * f.R; } } if (first) *first = Obs{e / zz, r / w * (u / zz) * (u / zz)}; return zz / z; }
  // the exchanged configuration in a scratch copy
  Sum near(Many &A, int i, int j) const { for (int v = 0; v < ng; v++) { int p = at(v, i), q = at(v, j); if (std::fabs(S[v].ratio(p, q)) > 1e-6) exchanged(A.S[v], S[v], p, q); else { vector<int> y(X); y[i] = -1; y[j] = 1; A.one(v, y.data()); } A.o[v] = observe(A.S[v]); } return join(A.S, A.o); }
  // the same without keeping the matrices: one scratch state that stays in the cache.  now = {i, j}: first carry out this exchange, which must be safe(), so that every matrix is read from memory once
  Sum peek(int i, int j, const int *now = nullptr) { static thread_local std::unique_ptr<Many> A; if (!A || A->S[0].N != N) A.reset(new Many(1)); State &T = A->S[0]; double l[64], g[64]; Obs2 q[64]; if (now) { X[now[0]] = -1; X[now[1]] = 1; }
    for (int v = 0; v < ng; v++) { int a = at(v, i), b = at(v, j); if (v + 1 < ng) for (size_t k = 0; k < size_t(N) * N; k += 64) __builtin_prefetch(&S[v + 1].M[k], 0, 2); if (now) S[v].swap(at(v, now[0]), at(v, now[1]));
      if (std::fabs(S[v].ratio(a, b)) > 1e-6) exchanged(T, S[v], a, b); else { vector<int> y(X); y[i] = -1; y[j] = 1; rebuild(T, v, y.data()); } l[v] = T.lg; g[v] = T.sg; q[v] = observe(T); } return join(l, g, q); }
  bool safe(int i, int j) const { for (int v = 0; v < ng; v++) if (!(std::fabs(S[v].ratio(at(v, i), at(v, j))) > 1e-3)) return false; return true; }
  void swap(int i, int j) { X[i] = -1; X[j] = 1; if (safe(i, j)) for (int v = 0; v < ng; v++) S[v].swap(at(v, i), at(v, j)); else set(X.data()); }
};
static Val value(const Sum &a) { double z = a.o.R / P.q, s = P.s / (1 + 1e-10 * z * z), u = a.o.E - P.m, v = a.o.W - P.w, c = 1 / (1 + z * z + v * v / (P.k * P.k)), g = -P.t * u + s * v, F = 1 + (1 - c) * (g + s * u * u); return {a.lg + std::min(300., c * g) + std::log(std::fabs(F)), (a.sg < 0) ^ (F < 0)}; }
static Many &scratch() { static thread_local std::unique_ptr<Many> A; if (!A || int(A->S.size()) != ng || A->S[0].N != N) A.reset(new Many); return *A; }
struct Memory {      // Slot of fast.cpp for the sum
  Many S; Val base, vlast; vector<int8_t> x, last; int age = 0; Memory() : x(N), last(N) {}
  void load(const int8_t *y) { vector<int> z(y, y + N); S.set(z.data()); x.assign(y, y + N); age = 0; base = value(S.see()); last = x; vlast = base; }
  bool move(int i, int j) { if (++age > 64 || !S.safe(i, j)) return false; S.swap(i, j); x[i] = -1; x[j] = 1; return true; }
  bool eval(const int8_t *y, Val &v) {
    int u[4], d[4], now[2]; bool go = false; int k = Slot::diff(y, x.data(), u, d); if (k == 0) { v = base; return true; } if (std::equal(y, y + N, last.data())) { v = vlast; return true; }
    int a[4], b[4], c[4], e[4]; if (k != 1 || last != x) { if (Slot::diff(y, last.data(), a, b) == 1 && Slot::diff(last.data(), x.data(), c, e) == 1 && k != 1) go = true; }      // the last proposal was accepted
    if (go) { if (++age > 64 || !S.safe(c[0], e[0])) return false; now[0] = c[0]; now[1] = e[0]; x = last; base = vlast; v = value(S.peek(a[0], b[0], now)); }
    else { if (k < 0) return false; if (k > 1) { while (k > 1) { if (!move(u[k - 1], d[k - 1])) return false; k--; } base = value(S.see()); if (Slot::diff(y, x.data(), u, d) != 1) return false; } v = value(S.peek(u[0], d[0])); }
    std::copy(y, y + N, last.begin()); vlast = v; return true; }
  Val get(const int8_t *y) { Val v; if (!eval(y, v)) { load(y); v = base; } return v; }
};
static vector<std::unique_ptr<Memory>> memory;
extern "C" {
int qmbl_init(const char *path) { int r = one_init(path); if (r) return r; FILE *h = std::fopen(path, "rb"); std::fseek(h, long(8 * (8 + size_t(N) * N + 3 * size_t(nb))), SEEK_SET); double a; if (std::fread(&a, 8, 1, h) != 1) return 4; vector<double> g(size_t(a) * N); if (std::fread(g.data(), 8, g.size(), h) != g.size()) return 5; std::fclose(h); vector<int> z(g.begin(), g.end()); versions(int(a), z.data()); memory.clear(); return 0; }
// the same from arrays; tw = t, m, q, s, w, k
void setup(int n, int bonds, const int *i, const int *j, const double *J, const double *F, const double *tw, int nv, const int *g) { N = n; nb = bonds; f.assign(F, F + size_t(n) * n); bi.assign(i, i + nb); bj.assign(j, j + nb); Jb.assign(J, J + nb); neighbours(); L = Lat{N, N / 2, nb, bi.data(), bj.data(), Jb.data(), f.data()}; P = Par2{tw[0], tw[1], tw[2], tw[3], tw[4], 0., tw[5]}; versions(nv, g); memory.clear(); }
void logpsi(const int8_t *x, int nc, int ns, double *re, double *im) {      // batches as in fast.cpp
  auto row = [&](int k) { return x + size_t(k) * ns; }; auto put = [&](int k, Val v) { re[k] = v.re; im[k] = v.neg ? M_PI : 0; }; int u[4], d[4];
  vector<int> start; vector<vector<int8_t>> centre; vector<int> lone; vector<int8_t> c(N);
  for (int k = 0; k < nc;) { int e = k;
    if (k + 2 < nc && Slot::diff(row(k), row(k + 1), u, d) >= 0 && Slot::diff(row(k), row(k + 2), u, d) >= 0) {
      for (int i = 0; i < N; i++) c[i] = int(row(k)[i]) + row(k + 1)[i] + row(k + 2)[i] > 0 ? 1 : -1; int s = 0; for (int i = 0; i < N; i++) s += c[i]; if (s) std::copy(row(k), row(k) + N, c.begin());
      while (e < nc) { int g = Slot::diff(row(e), c.data(), u, d); if (g < 0 || g > (s ? 4 : 1)) break; e++; } }
    if (e - k < 3) { lone.push_back(k++); continue; } for (int p = k; p < e; p += 64) { start.push_back(p); start.push_back(std::min(e, p + 64)); centre.push_back(c); } k = e; }
  bool chain = int(lone.size()) == nc && nc <= 4096; if (chain && int(memory.size()) < nc) memory.resize(nc);
#pragma omp parallel
  { std::unique_ptr<Memory> own;
#pragma omp for schedule(dynamic, 1) nowait
    for (int g = 0; g < int(centre.size()); g++) { if (!own) own.reset(new Memory); own->load(centre[g].data()); for (int k = start[2 * g]; k < start[2 * g + 1]; k++) { Val v; if (!own->eval(row(k), v)) { own->load(row(k)); v = own->base; } put(k, v); } }
#pragma omp for schedule(dynamic, 4)
    for (int l = 0; l < int(lone.size()); l++) { int k = lone[l]; if (chain) { if (!memory[k]) { memory[k].reset(new Memory); memory[k]->load(row(k)); } put(k, memory[k]->get(row(k))); } else { if (!own) own.reset(new Memory); own->load(row(k)); put(k, own->base); } }
  }
}
// log, sign and energy of every version alone
void parts(int ns, const int *x, double *o) {
#pragma omp parallel for schedule(dynamic, 8)
  for (int s = 0; s < ns; s++) { Many M; M.set(x + size_t(s) * N); M.see(); for (int v = 0; v < ng; v++) { double *q = o + 3 * (size_t(s) * ng + v); q[0] = M.S[v].lg; q[1] = M.S[v].sg; q[2] = M.o[v].E; } } }
// d log|Psi| / d f_k of the plain sum, f(i, j) = parameter cls[i*N+j]; size: sum |phi_g| / |Psi|, large where the versions cancel
void slopes(int K, const int *cls, int ns, const int *x, double *O, double *size) {
#pragma omp parallel for schedule(dynamic, 8)
  for (int s = 0; s < ns; s++) { Many M; M.set(x + size_t(s) * N); double *o = O + size_t(s) * K, m = M.top(), z = 0, u = 0; std::fill(o, o + K, 0.); for (auto &S : M.S) { double a = S.sg * std::exp(S.lg - m); z += a; u += std::fabs(a); } size[s] = u / std::fabs(z);
    for (int v = 0; v < ng; v++) { auto &S = M.S[v]; double a = S.sg * std::exp(S.lg - m) / z; for (int b = 0; b < L.n; b++) for (int c = 0; c < L.n; c++) o[cls[flip[v] ? size_t(S.dn[b]) * N + S.up[c] : size_t(S.up[c]) * N + S.dn[b]]] -= a * S.M[size_t(2 * b + 1) * N + 2 * c]; } } }
// E, R, W of the sum at x and at every exchange of a bond, with h_b = J_b / 2 Psi(x_b) / Psi(x); same layout as table2 of pair.cpp, so second.py can tune from it
static void around(const Many &M, const Sum &a, double *q) { Many &A = scratch(); for (int b = 0; b < nb; b++, q += 4) { q[0] = q[1] = q[2] = q[3] = 0; int i = bi[b], j = bj[b]; if (M.X[i] == M.X[j]) continue; if (M.X[i] < 0) std::swap(i, j); Sum c = M.near(A, i, j); q[0] = c.o.E; q[1] = c.o.R; q[2] = c.o.W; q[3] = .5 * Jb[b] * std::exp(c.lg - a.lg) * c.sg * a.sg; } q[0] = a.o.E; q[1] = a.o.R; q[2] = a.o.W; q[3] = 0; }
void table(int ns, const int *x, double *o) {
#pragma omp parallel for schedule(dynamic, 1)
  for (int s = 0; s < ns; s++) { Many M; M.set(x + size_t(s) * N); around(M, M.see(), o + size_t(s) * (nb + 1) * 4); } }
// Sampling: |Psi|^2 first, then the first-order factor with t1, then the rest.  guide c > 0 samples sqrt(F^2 + c^2).  mode 0: no factor; every: local energy for one sample in `every`.  out per sample: E, R, W, F, local energy.  tab: the tables of `around`, or null
void sample(int mode, double t1, double c0, int chains, long seed, int burn, int count, int thin, int every, int *x, double *out, int *xs, double *acc, double *tab) {
  Par P1{t1, P.m, P.q, 2.}; const int T = count * thin; auto F = [&](const Obs2 &o) { double f = P.F(o); return c0 == 0 ? f : std::sqrt(f * f + c0 * c0); };
#pragma omp parallel for schedule(dynamic, 1)
  for (int c = 0; c < chains; c++) {
    Rng r(seed * 1000003L + c); Many M; M.set(x + size_t(c) * N); Sum a = M.see(); double Fa = F(a.o), Ga = P1.F({a.o.E, a.o.R}); long na = 0; Many &A = scratch();
    for (int sw = -burn; sw < T; sw++) {
      if ((sw & 7) == 0) { vector<int> y(M.X); M.set(y.data()); a = M.see(); Fa = F(a.o); Ga = P1.F({a.o.E, a.o.R}); }
      for (int k = 0; k < N; k++) { int i, j; if (r() < .2) { i = int(r() * N); j = int(r() * N); } else { int b = int(r() * nb); i = bi[b]; j = bj[b]; } if (M.X[i] == M.X[j]) continue; if (M.X[i] < 0) std::swap(i, j);
        double w = M.ratio(i, j); if (w * w < r()) continue; if (!mode) { M.swap(i, j); na++; continue; }
        Obs e; M.ratio(i, j, &e); double g = P1.F(e), z = g / Ga; if (!(z * z >= r())) continue; Sum b = M.near(A, i, j); double Fb = F(b.o), y = Fb / Fa / z; if (!(y * y >= r())) continue; std::swap(M.S, A.S); M.X[i] = -1; M.X[j] = 1; a = b; Fa = Fb; Ga = g; na++; }
      if (sw >= 0 && sw % thin == thin - 1) { size_t s = size_t(c) * count + sw / thin; double *q = out + 5 * s; if (!mode) a = M.see(); q[0] = a.o.E; q[1] = a.o.R; q[2] = a.o.W; q[3] = F(a.o); q[4] = NAN; std::copy(M.X.begin(), M.X.end(), xs + s * N);
        if ((every && (sw / thin) % every == 0) || tab) { vector<double> mine; double *z = tab ? tab + s * (nb + 1) * 4 : (mine.resize(size_t(nb + 1) * 4), mine.data()); around(M, a, z); q[4] = 0; for (int b = 0; b < nb; b++) q[4] += M.X[bi[b]] == M.X[bj[b]] ? Jb[b] / 4 : z[4 * b + 3] * F({z[4 * b], z[4 * b + 1], z[4 * b + 2]}) / q[3] - Jb[b] / 4; } }
    }
    std::copy(M.X.begin(), M.X.end(), x + size_t(c) * N); acc[c] = double(na) / (double(N) * (burn + T));
  }
}
}
