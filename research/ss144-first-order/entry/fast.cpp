// The same function as state.py (JAX).  A configuration one exchange away from a stored one uses elx and needs no update.
//   g++ -O3 -march=native -ffast-math -fno-finite-math-only -fopenmp -shared -fPIC -o libfast.so fast.cpp
//   --state c:libfast.so --params state.bin
#include "pair.cpp"
#include <omp.h>
#include <cstdint>
#include <cstdio>
#include <memory>
static int N, nb; static vector<double> f, Jb; static vector<int> bi, bj; static Par P; static Lat L;
extern "C" int qmbl_init(const char *path) {
  FILE *h = std::fopen(path, "rb"); if (!h) return 1; double a[8]; if (std::fread(a, 8, 8, h) != 8) return 2; N = int(a[0]); nb = int(a[1]); P = Par{a[2], a[3], a[4], 2.};
  f.resize(size_t(N) * N); vector<double> b(3 * nb); if (std::fread(f.data(), 8, f.size(), h) != f.size() || std::fread(b.data(), 8, b.size(), h) != b.size()) return 3; std::fclose(h);
  bi.resize(nb); bj.resize(nb); Jb.resize(nb); for (int k = 0; k < nb; k++) { bi[k] = int(b[3 * k]); bj[k] = int(b[3 * k + 1]); Jb[k] = b[3 * k + 2]; }
  L = Lat{N, N / 2, nb, bi.data(), bj.data(), Jb.data(), f.data()}; omp_set_num_threads(3); return 0;
}
struct Val { double re; int neg; };
static Val value(const Obs &o, double lg, int neg) { double u = o.E - P.m, a = P.weight(o), F = 1 - P.t * (1 - a) * u; return {lg - P.t * a * u + std::log(std::fabs(F)), neg ^ (F < 0)}; }
struct Slot {
  State S; Val base; vector<int8_t> x, last; Val vlast; int age = 0; Slot() : S(L), x(N), last(N) {}
  static void fresh(State &A, const int8_t *y) { vector<int> z(y, y + N); A.set(z.data()); int odd = 0; for (int i = 0; i < N; i++) if (y[i] > 0) odd ^= i & 1; if (odd) A.sg = -A.sg; }
  void load(const int8_t *y) { fresh(S, y); std::copy(y, y + N, x.begin()); age = 0; base = value(S.el(), S.lg, S.sg < 0); last = x; vlast = base; }
  static int diff(const int8_t *y, const int8_t *z, int *u, int *d) { int a = 0, b = 0; for (int i = 0; i < N; i++) if (y[i] != z[i]) { if (z[i] > 0) { if (a == 4) return -1; u[a++] = i; } else { if (b == 4) return -1; d[b++] = i; } } return a == b ? a : -1; }
  bool move(int i, int j) { double r = S.ratio(i, j); if (!(std::fabs(r) > 1e-3) || ++age > 32) return false; S.swap(i, j); x[i] = -1; x[j] = 1; return true; }
  Val near(const int8_t *y, int i, int j) { double r = S.ratio(i, j);
    if (std::fabs(r) > 1e-6) return value(S.elx(i, j), S.lg + std::log(std::fabs(r)), (S.sg < 0) ^ (r < 0));
    static thread_local std::unique_ptr<State> A; if (!A) A.reset(new State(L)); fresh(*A, y); return value(A->el(), A->lg, A->sg < 0); }
  bool eval(const int8_t *y, Val &v) {
    int u[4], d[4], k = diff(y, x.data(), u, d); if (k < 0) return false; if (k == 0) { v = base; return true; }
    if (std::equal(y, y + N, last.data())) { v = vlast; return true; }
    if (k > 1) { int a[4], b[4]; if (diff(y, last.data(), a, b) == 1 && diff(last.data(), x.data(), u, d) == 1) { if (!move(u[0], d[0])) return false; base = vlast; }
      else { while (k > 1) { if (!move(u[k - 1], d[k - 1])) return false; k--; } base = value(S.el(), S.lg, S.sg < 0); }
      if (diff(y, x.data(), u, d) != 1) return false; }
    v = near(y, u[0], d[0]); std::copy(y, y + N, last.begin()); vlast = v; return true; }
  Val get(const int8_t *y) { Val v; if (!eval(y, v)) { load(y); v = base; } return v; }
};
static vector<std::unique_ptr<Slot>> slots;
extern "C" void logpsi(const int8_t *x, int nc, int ns, double *re, double *im) {
  auto row = [&](int k) { return x + size_t(k) * ns; }; auto put = [&](int k, Val v) { re[k] = v.re; im[k] = v.neg ? M_PI : 0; }; int u[4], d[4];
  vector<int> start; vector<vector<int8_t>> centre; vector<int> lone; vector<int8_t> c(N);
  for (int k = 0; k < nc;) { int e = k;
    if (k + 2 < nc && Slot::diff(row(k), row(k + 1), u, d) >= 0 && Slot::diff(row(k), row(k + 2), u, d) >= 0) {
      for (int i = 0; i < N; i++) c[i] = int(row(k)[i]) + row(k + 1)[i] + row(k + 2)[i] > 0 ? 1 : -1; int s = 0; for (int i = 0; i < N; i++) s += c[i];
      if (s) std::copy(row(k), row(k) + N, c.begin());
      while (e < nc) { int g = Slot::diff(row(e), c.data(), u, d); if (g < 0 || g > (s ? 4 : 1)) break; e++; } }
    if (e - k < 3) { lone.push_back(k++); continue; } for (int p = k; p < e; p += 64) { start.push_back(p); start.push_back(std::min(e, p + 64)); centre.push_back(c); } k = e; }
  bool chain = int(lone.size()) == nc && nc <= 4096; if (chain && int(slots.size()) < nc) slots.resize(nc);
#pragma omp parallel
  { std::unique_ptr<Slot> own;
#pragma omp for schedule(dynamic, 1) nowait
    for (int g = 0; g < int(centre.size()); g++) { if (!own) own.reset(new Slot); own->load(centre[g].data()); for (int k = start[2 * g]; k < start[2 * g + 1]; k++) { Val v; if (!own->eval(row(k), v)) { own->load(row(k)); v = own->base; } put(k, v); } }
#pragma omp for schedule(dynamic, 8)
    for (int l = 0; l < int(lone.size()); l++) { int k = lone[l]; if (chain) { if (!slots[k]) { slots[k].reset(new Slot); slots[k]->load(row(k)); } put(k, slots[k]->get(row(k))); } else { if (!own) own.reset(new Slot); own->load(row(k)); put(k, own->base); } }
  }
}
