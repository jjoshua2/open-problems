// The same function as state.py (JAX) and state.cpp, with memory: a configuration one exchange away from a stored one costs one update instead of an inverse.
//   g++ -O3 -march=native -ffast-math -fno-finite-math-only -fopenmp -shared -fPIC -o libfast.so fast.cpp
//   --state c:libfast.so --params state.bin
// The value depends on x alone, up to rounding: a stored matrix is rebuilt after 64 updates, and also when an update would divide by a small ratio.
// Two kinds of batch are recognised.  Sampler batches: row i is the next proposal of chain i.  Local-energy batches: neighbouring rows are exchanges of one common configuration.
#include "pair.cpp"
#include <cstdint>
#include <cstdio>
#include <memory>
static int N, nb; static vector<double> f, Jb; static vector<int> bi, bj; static vector<int> ptr, idx; static Par2 P; static Lat L;
extern "C" int qmbl_init(const char *path) {
  FILE *h = std::fopen(path, "rb"); if (!h) return 1; double a[8]; if (std::fread(a, 8, 8, h) != 8) return 2; N = int(a[0]); nb = int(a[1]); P = Par2{a[2], a[3], a[4], a[5], a[6], 0., a[7]};
  f.resize(size_t(N) * N); vector<double> b(3 * nb); if (std::fread(f.data(), 8, f.size(), h) != f.size() || std::fread(b.data(), 8, b.size(), h) != b.size()) return 3; std::fclose(h);
  bi.resize(nb); bj.resize(nb); Jb.resize(nb); for (int k = 0; k < nb; k++) { bi[k] = int(b[3 * k]); bj[k] = int(b[3 * k + 1]); Jb[k] = b[3 * k + 2]; }
  ptr.assign(1, 0); idx.clear(); for (int k = 0; k < nb; k++) { for (int l = 0; l < nb; l++) if (bi[k] == bi[l] || bi[k] == bj[l] || bj[k] == bi[l] || bj[k] == bj[l]) idx.push_back(l); ptr.push_back(int(idx.size())); }
  L = Lat{N, N / 2, nb, bi.data(), bj.data(), Jb.data(), f.data()}; return 0;
}
static const double POLY = 0.85;   // same weight as state.py
struct Val { double re; int neg; };
// log|Psi| and its sign, from a state whose matrix is up to date
static Val value(const State &S, double lg, int neg) { static thread_local Work w; static thread_local vector<double> h; h.resize(nb); Obs2 o = obs2_all(S, Near{ptr.data(), idx.data()}, h, w); double z = o.R / P.q, s = P.s / (1 + 1e-10 * z * z), u = o.E - P.m, v = o.W - P.w, a = 1 / (1 + z * z + v * v / (P.k * P.k)), G = -P.t * u + s * v, F = 1 + (1 - a) * POLY * (G + s * u * u); return {lg + std::min(300., a * G) + std::log(std::fabs(F)), neg ^ (F < 0)}; }
struct Slot {
  State S; Val base; vector<int8_t> x, last; Val vlast; int age = 0; Slot() : S(L), x(N), last(N) {}
  void load(const int8_t *y) { vector<int> z(y, y + N); S.set(z.data()); int odd = 0; for (int i = 0; i < N; i++) { x[i] = y[i]; if (y[i] > 0) odd ^= i & 1; } if (odd) S.sg = -S.sg; age = 0; base = value(S, S.lg, S.sg < 0); last = x; vlast = base; }
  // sites where y differs from z: first the ones that are up in z, then the ones that are down; returns the number of exchanges, or -1 if there are more than 4
  static int diff(const int8_t *y, const int8_t *z, int *u, int *d) { int a = 0, b = 0; for (int i = 0; i < N; i++) if (y[i] != z[i]) { if (z[i] > 0) { if (a == 4) return -1; u[a++] = i; } else { if (b == 4) return -1; d[b++] = i; } } return a == b ? a : -1; }
  bool move(int i, int j) { double r = S.ratio(i, j); if (!(std::fabs(r) > 1e-3) || ++age > 64) return false; S.swap(i, j); x[i] = -1; x[j] = 1; return true; }
  // one exchange away: the matrix is updated in a scratch copy, or rebuilt if the update would divide by a small ratio
  Val near(const int8_t *y, int i, int j) { static thread_local std::unique_ptr<State> A; if (!A || A->N != N) A.reset(new State(L)); double r = S.ratio(i, j); if (std::fabs(r) > 1e-6) { A->assign(S); A->swap(i, j); return value(*A, A->lg, A->sg < 0); }
    vector<int> z(y, y + N); A->set(z.data()); int odd = 0; for (int k = 0; k < N; k++) if (y[k] > 0) odd ^= k & 1; return value(*A, A->lg, (A->sg < 0) ^ odd); }
  bool eval(const int8_t *y, Val &v) {      // false: too far away, or an update would be inaccurate
    int u[4], d[4], k = diff(y, x.data(), u, d); if (k < 0) return false; if (k == 0) { v = base; return true; }
    if (std::equal(y, y + N, last.data())) { v = vlast; return true; }
    if (k > 1) { int a[4], b[4]; if (diff(y, last.data(), a, b) == 1 && diff(last.data(), x.data(), u, d) == 1) { if (!move(u[0], d[0])) return false; base = vlast; }     // the last proposal was accepted
      else { while (k > 1) { if (!move(u[k - 1], d[k - 1])) return false; k--; } base = value(S, S.lg, S.sg < 0); }
      if (diff(y, x.data(), u, d) != 1) return false; }
    v = near(y, u[0], d[0]); std::copy(y, y + N, last.begin()); vlast = v; return true; }
  Val get(const int8_t *y) { Val v; if (!eval(y, v)) { load(y); v = base; } return v; }
};
static vector<std::unique_ptr<Slot>> slots;
extern "C" void logpsi(const int8_t *x, int nc, int ns, double *re, double *im) {
  auto row = [&](int k) { return x + size_t(k) * ns; }; auto put = [&](int k, Val v) { re[k] = v.re; im[k] = v.neg ? M_PI : 0; }; int u[4], d[4];
  // groups of neighbouring rows, each within one exchange of a common configuration (their majority)
  vector<int> start; vector<vector<int8_t>> centre; vector<int> lone; vector<int8_t> c(N);
  for (int k = 0; k < nc;) { int e = k;
    if (k + 2 < nc && Slot::diff(row(k), row(k + 1), u, d) >= 0 && Slot::diff(row(k), row(k + 2), u, d) >= 0) {
      for (int i = 0; i < N; i++) c[i] = int(row(k)[i]) + row(k + 1)[i] + row(k + 2)[i] > 0 ? 1 : -1; int s = 0; for (int i = 0; i < N; i++) s += c[i];
      if (s) std::copy(row(k), row(k) + N, c.begin());
      while (e < nc) { int g = Slot::diff(row(e), c.data(), u, d); if (g < 0 || g > (s ? 4 : 1)) break; e++; } }
    if (e - k < 3) { lone.push_back(k++); continue; } for (int p = k; p < e; p += 64) { start.push_back(p); start.push_back(std::min(e, p + 64)); centre.push_back(c); } k = e; }     // pieces of 64 rows, to share the work between cores
  bool chain = int(lone.size()) == nc && nc <= 4096; if (chain && int(slots.size()) < nc) slots.resize(nc);
#pragma omp parallel
  { std::unique_ptr<Slot> own;
#pragma omp for schedule(dynamic, 1) nowait
    for (int g = 0; g < int(centre.size()); g++) { if (!own) own.reset(new Slot); own->load(centre[g].data()); for (int k = start[2 * g]; k < start[2 * g + 1]; k++) { Val v; if (!own->eval(row(k), v)) { own->load(row(k)); v = own->base; } put(k, v); } }
#pragma omp for schedule(dynamic, 8)
    for (int l = 0; l < int(lone.size()); l++) { int k = lone[l]; if (chain) { if (!slots[k]) { slots[k].reset(new Slot); slots[k]->load(row(k)); } put(k, slots[k]->get(row(k))); } else { if (!own) own.reset(new Slot); own->load(row(k)); put(k, own->base); } }
  }
}
