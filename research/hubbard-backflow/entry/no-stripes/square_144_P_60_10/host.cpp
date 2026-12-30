// log psi of a paired conditioned-backflow state with two-body response (prf.cpp) for the QMBL verifier, as a python host state (host_state.py).
// Input: int8 configurations (n, 2 L), down occupations first. Double precision throughout.
// A row is evaluated by the update formulas from a nearby configuration whose matrices are kept: for batches of Markov chains the
// configuration the same row held before, for connected configurations their common parent. Any other row is computed from scratch.
// Same bookkeeping as cbf_host.cpp of research/hubbard-backflow/entry/wide.
#include "prf.cpp"
typedef RChain Ch;
#include <memory>
static bool refreshed(Ch& c) { c.ca = false; return c.rebuild(); }
static void fixed(Ch& c) { c.cache(); c.ca = true; }          // products kept for many proposals from one configuration
static double amplitude(const Ch& c) { return fabs(c.ratio); }
static double whole(const Ch& c) { return c.logpsi() + log(fabs(c.c0 + c.cs)); }
static int sgn(const Ch& c) { return c.c0 + c.cs < 0 ? -c.sg : c.sg; }
static const int SLOTS = 128;                                 // chains kept, about 16 MB each at 144 sites; 512 of them ran a 16 GB machine out of memory with two runs side by side
static const int REFRESH = 40; static const double SMALL = 0.1;      // accepted moves between recomputations; a move that shrinks the amplitude more than this is followed by one, as updates lose digits there
struct Kept { std::unique_ptr<Ch> c; std::vector<int8_t> last; int age = 0, order = 1; bool have = false; };      // order: sign of the electrons' order in c against the order by site
struct Host { Model m; RPar p; const double *F = nullptr, *coef = nullptr; double c0 = 1; std::vector<std::vector<double>> store; std::vector<std::vector<int>> istore; std::vector<Kept> slot, local; long full = 0, step = 0, near = 0; };

// sites where a and b differ, at most `most` of them; returns most + 1 when there are more
static int differ(int L, const int8_t* a, const int8_t* b, int* at, int most) {
  int n = 0; for (int i = 0; i < L; i++) if (a[i] != b[i]) { if (n == most) return most + 1; at[n++] = i; }
  return n;
}
static int order_sign(const Ch& c) {                          // parity of the permutation that sorts c.at
  std::vector<std::pair<int, int>> v(c.N); for (int i = 0; i < c.N; i++) v[i] = {c.at[i], i};
  std::sort(v.begin(), v.end()); std::vector<char> seen(c.N, 0); int s = 1;
  for (int i = 0; i < c.N; i++) if (!seen[i]) { int l = 0; for (int j = i; !seen[j]; j = v[j].second) { seen[j] = 1; l++; } if (!(l & 1)) s = -s; }
  return s;
}
struct Value { double l; int sg; };
// psi(y) from the matrices of c, if y is c's configuration or one move away from it; otherwise false. order: order_sign of c
static bool near_value(Ch& c, const int8_t* y, int order, Value& o) {
  int at[2], n = differ(c.L, c.s.data(), y, at, 2);
  if (n == 0) { o = {whole(c), sgn(c) * order}; return true; }
  if (n != 2) return false;
  const int a = at[0], b = at[1], xa = c.s[a], xb = c.s[b], ya = y[a], yb = y[b];
  if ((xa & 1) + (xb & 1) != (ya & 1) + (yb & 1) || (xa >> 1) + (xb >> 1) != (ya >> 1) + (yb >> 1)) return false;
  int jumped = 0; for (int t = 0; t < 2; t++) if ((xa ^ ya) >> t & 1) for (int i = a + 1; i < b; i++) jumped += y[i] >> t & 1;
  const double r = c.prepare(a, b, ya, yb);
  if (r == 0) { o = {-INFINITY, 1}; return true; }
  const double f = c.factor(); o = {f == 0 ? -INFINITY : c.logpsi() + c.dj + log(amplitude(c)) + log(fabs(f)), c.sg * order * (r < 0 ? -1 : 1) * (f < 0 ? -1 : 1) * (jumped & 1 ? -1 : 1)}; return true;
}
// Common parent of row r and its neighbours, site by site the state most of WINDOW rows have. One electron gives up to 8 rows in a row that share a changed
// site (16 with diagonal hops), so the window is wider than twice that. False if r is not one move away from the result.
static const int WINDOW = 40;
static bool parent(int L, const int8_t* S, int64_t n, int64_t r, int8_t* par) {
  const int8_t* y = S + r * L; int nu = 0, nd = 0, at[2]; for (int i = 0; i < L; i++) { nu += y[i] & 1; nd += y[i] >> 1; }
  for (int64_t lo : {r, r - WINDOW + 1}) {
    if (lo < 0 || lo + WINDOW > n) continue;
    int mu = 0, md = 0; for (int i = 0; i < L; i++) { int c[4] = {0, 0, 0, 0}; for (int64_t q = lo; q < lo + WINDOW; q++) c[S[q * L + i]]++; par[i] = (int8_t)(std::max_element(c, c + 4) - c); mu += par[i] & 1; md += par[i] >> 1; }
    if (mu == nu && md == nd && differ(L, par, y, at, 2) <= 2) return true;
  }
  return false;
}
extern "C" {
Host* host_new(const Pars* p, const double* F, const RPar* r, const double* coef, double c0) {      // the arrays of r and coef stay with Python, the rest is copied
  Host* h = new Host; h->p = *r; h->coef = coef; h->c0 = c0; tables(); *(Pars*)&h->m = *p; Pars& q = h->m; const size_t L = p->L;
  auto keep = [&](const double*& a, size_t n) { h->store.emplace_back(a, a + n); a = h->store.back().data(); };
  auto keepi = [&](const int*& a, size_t n) { h->istore.emplace_back(a, a + n); a = h->istore.back().data(); };
  keep(q.Phi, 2 * L * p->N); keep(q.b, p->KB); keep(q.f0, 1024); keep(q.fm, 1024); keep(q.hop, 64); keep(q.kap, 40); keep(q.ja, 1024);
  keep(q.prof, L); keep(q.w, L * L); keep(q.u, L * L); keep(q.v, L * L); keepi(q.nn, 4 * L); keepi(q.nbB, L * p->KB); keepi(q.dg, 4 * L); if (q.sB) { keep(q.sB, L * p->KB); keep(q.sn, 4 * L); keep(q.sd, 4 * L); } if (F) { h->F = F; keep(h->F, 4 * L * L); } h->m.prep(); return h;
}
void host_stats(Host* h, int64_t* o) { o[0] = h->full; o[1] = h->step; o[2] = h->near; }
void host_logpsi(Host* h, int64_t n, const int8_t* x, double* out) {     // out (n, 2): log|psi|, phase
  scipy_openblas_set_num_threads64_(1); const int L = h->m.L; std::vector<int8_t> S((size_t)n * L); long full = 0, step = 0, near = 0;
  #pragma omp parallel for schedule(static)
  for (int64_t r = 0; r < n; r++) for (int i = 0; i < L; i++) S[r * L + i] = (int8_t)(x[r * 2 * L + L + i] + 2 * x[r * 2 * L + i]);
  auto put = [&](int64_t r, Value v) { out[2 * r] = v.l; out[2 * r + 1] = v.sg < 0 ? M_PI : 0.0; };
  auto fresh = [&](Kept& k, const int8_t* y) {                // matrices of y from scratch
    if (!k.c) { k.c.reset(new Ch); k.c->start(&h->m, h->F, &h->p, h->coef, h->c0); }
    memcpy(k.c->s.data(), y, L); k.age = 0; k.order = 1; if (refreshed(*k.c)) return true; k.c.reset(); return false; };
  int at[4]; bool chains = n <= SLOTS && !(n > 2 && differ(L, &S[0], &S[L], at, 4) <= 4 && differ(L, &S[L], &S[2 * L], at, 4) <= 4);
  if (chains) {
    if (h->slot.empty()) h->slot.resize(SLOTS);
    #pragma omp parallel for schedule(dynamic, 1) reduction(+ : full, step, near)
    for (int64_t r = 0; r < n; r++) {
      Kept& k = h->slot[r]; const int8_t* y = &S[r * L]; Value v;
      if (k.c && near_value(*k.c, y, k.order, v)) { near++; k.last.assign(y, y + L); put(r, v); continue; }
      if (k.c && memcmp(k.c->s.data(), k.last.data(), L) && near_value(*k.c, k.last.data(), k.order, v) && std::isfinite(v.l)) {      // the chain moved to the configuration asked last
        const bool lossy = amplitude(*k.c) < SMALL; k.c->take(); step++;
        if (++k.age >= REFRESH || lossy) { if (!fresh(k, k.last.data())) k.age = 0; } else k.order = order_sign(*k.c);
        if (k.c && near_value(*k.c, y, k.order, v)) { near++; k.last.assign(y, y + L); put(r, v); continue; }
      }
      full++; k.last.assign(y, y + L); if (fresh(k, y)) put(r, {whole(*k.c), sgn(*k.c)}); else put(r, {-INFINITY, 1});
    }
  } else {
    const int nt = omp_get_max_threads(); if ((int)h->local.size() < nt) h->local.resize(nt);
    const int64_t part = std::min<int64_t>(1024, (n + nt - 1) / nt);
    #pragma omp parallel reduction(+ : full, near)
    { Kept& k = h->local[omp_get_thread_num()]; bool& have = k.have; std::vector<int8_t> par(L);      // the parent stays for the next call: a caller may ask in small batches
      #pragma omp for schedule(dynamic, part)
      for (int64_t r = 0; r < n; r++) {
        const int8_t* y = &S[r * L]; Value v; if (have && near_value(*k.c, y, 1, v)) { near++; put(r, v); continue; }
        const int8_t* from = parent(L, S.data(), n, r, par.data()) ? par.data() : y;
        full++; have = fresh(k, from); if (have) fixed(*k.c);
        if (have && near_value(*k.c, y, 1, v)) { put(r, v); continue; }
        full++; have = fresh(k, y); if (!have) { put(r, {-INFINITY, 1}); continue; }
        fixed(*k.c); put(r, {whole(*k.c), sgn(*k.c)});
      }
    }
  }
  h->full += full; h->step += step; h->near += near;
}
}
