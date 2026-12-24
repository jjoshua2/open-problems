// log psi of a conditioned propagator-backflow state (cbf.cpp) for the QMBL verifier, as a python host state (cbf_host_state.py).
// Input: int8 configurations (n, 2 L), down occupations first. Double precision throughout.
// A row is evaluated as a small determinant from a nearby configuration whose matrices are kept: for batches of Markov chains the
// configuration the same row held before, for connected configurations their common parent. Any other row is computed from scratch.
#ifdef RESPONSE                                               // rbf_host_state.py: with the two-body response of rbf.cpp
#include "rbf.cpp"
typedef RChain<double> Ch;
static inline double rest(Ch& c) { return c.factor(); }      // ratio of the bracket for the move prepared last
static inline int sign(const Ch& c) { return c.sg0() * (c.c0 + c.cs < 0 ? -1 : 1); }
#else
#include "cbf.cpp"
typedef Chain<double> Ch;
static inline double rest(Ch&) { return 1; }
static inline int sign(const Ch& c) { return c.sg; }
#endif
#include <memory>
static const int SLOTS = 512, REFRESH = 1000, WIN = 63;                  // chains kept; accepted moves between recomputations
struct Value { double l; int sg; };
struct Kept { std::unique_ptr<Ch> c; std::vector<int8_t> last, last2; int age = 0, order = 1; bool ready = false; Value now{0, 1}; };    // last, last2: the two configurations asked most recently; ready: c is prepared for the move to last
                                                                                             // order: sign of the electrons' order in c against the order by site
struct Host { Model m;
#ifdef RESPONSE
  RPars q; std::vector<double> coef; double c0;
  void init(Ch& c) const { c.init(&m, &q, coef.data(), c0); }
#else
  void init(Ch& c) const { c.init(&m); }
#endif
  std::vector<std::vector<double>> store; std::vector<std::vector<int>> istore; std::vector<Kept> slot, local; long full = 0, step = 0, near = 0; };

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
// psi(y) from the matrices of c, if y is c's configuration or one move away from it; otherwise false. order: order_sign of c
static bool near_value(Ch& c, const int8_t* y, int order, Value& o) {
  int at[2], n = differ(c.L, c.s.data(), y, at, 2);
  if (n == 0) { o = {c.logpsi(), sign(c) * order}; return true; }
  if (n != 2) return false;
  const int a = at[0], b = at[1], xa = c.s[a], xb = c.s[b], ya = y[a], yb = y[b];
  if ((xa & 1) + (xb & 1) != (ya & 1) + (yb & 1) || (xa >> 1) + (xb >> 1) != (ya >> 1) + (yb >> 1)) return false;
  int jumped = 0; for (int t = 0; t < 2; t++) if ((xa ^ ya) >> t & 1) for (int i = a + 1; i < b; i++) jumped += y[i] >> t & 1;
  double r = c.prepare(a, b, ya, yb); if (r == 0) { o = {-INFINITY, 1}; return true; }
  const double f = rest(c); o = {c.logpsi() + c.dj + log(fabs(c.det)) + log(fabs(f)), sign(c) * order * (r < 0 ? -1 : 1) * (f < 0 ? -1 : 1) * (jumped & 1 ? -1 : 1)}; return true;
}
extern "C" {
Host* host_new(const Pars* p) {                               // copies the arrays
  Host* h = new Host; *(Pars*)&h->m = *p; Pars& q = h->m; const size_t L = p->L;
  auto keep = [&](const double*& a, size_t n) { h->store.emplace_back(a, a + n); a = h->store.back().data(); };
  auto keepi = [&](const int*& a, size_t n) { h->istore.emplace_back(a, a + n); a = h->istore.back().data(); };
  keep(q.Phi, 2 * L * p->N); keep(q.b, p->KB); keep(q.f0, 1024); keep(q.fm, 1024); keep(q.hop, 64); keep(q.kap, 40); keep(q.ja, 1024);
  keep(q.prof, L); keep(q.w, L * L); keep(q.u, L * L); keep(q.v, L * L); keepi(q.nn, 4 * L); keepi(q.nbB, L * p->KB); h->m.prep(); return h;
}
#ifdef RESPONSE
void host_response(Host* h, const RPars* p, const double* coef, double c0) {
  RPars& q = h->q; q = *p; const size_t L = h->m.L; h->c0 = c0; h->coef.assign(coef, coef + (size_t)q.ncl * q.nsh * NTOT); tables();
  auto keep = [&](const double*& a, size_t n) { h->store.emplace_back(a, a + n); a = h->store.back().data(); }; auto keepi = [&](const int*& a, size_t n) { h->istore.emplace_back(a, a + n); a = h->istore.back().data(); };
  keep(q.g, 4 * L * L); keep(q.bPhi, 2 * L * h->m.N); keep(q.eta, L); keepi(q.nbS, L * q.ns); keepi(q.shS, q.ns); keepi(q.bk, q.ns); keepi(q.ycl, L); keepi(q.dxy, 2 * q.ns);
}
#endif
void host_stats(Host* h, int64_t* o) { o[0] = h->full; o[1] = h->step; o[2] = h->near; }
void host_logpsi(Host* h, int64_t n, const int8_t* x, double* out) {     // out (n, 2): log|psi|, phase
  scipy_openblas_set_num_threads64_(1); const int L = h->m.L; std::vector<int8_t> S((size_t)n * L); long full = 0, step = 0, near = 0;
  #pragma omp parallel for schedule(static)
  for (int64_t r = 0; r < n; r++) for (int i = 0; i < L; i++) S[r * L + i] = (int8_t)(x[r * 2 * L + L + i] + 2 * x[r * 2 * L + i]);
  auto put = [&](int64_t r, Value v) { out[2 * r] = v.l; out[2 * r + 1] = v.sg < 0 ? M_PI : 0.0; };
  auto fresh = [&](Kept& k, const int8_t* y) {                // matrices of y from scratch
    if (!k.c) { k.c.reset(new Ch); h->init(*k.c); }
    memcpy(k.c->s.data(), y, L); k.age = 0; k.order = 1; if (k.c->refresh()) return true; k.c.reset(); return false; };
  int at[4]; bool chains = n <= SLOTS && !(n > 2 && differ(L, &S[0], &S[L], at, 4) <= 4 && differ(L, &S[L], &S[2 * L], at, 4) <= 4);
  if (chains) {
    if (h->slot.empty()) h->slot.resize(SLOTS);
    #pragma omp parallel for schedule(dynamic, 1) reduction(+ : full, step, near)
    for (int64_t r = 0; r < n; r++) {
      Kept& k = h->slot[r]; const int8_t* y = &S[r * L]; Value v;
      auto asked = [&](bool ready) { std::swap(k.last, k.last2); k.last.assign(y, y + L); k.ready = ready; };
      if (k.c && near_value(*k.c, y, k.order, v)) { near++; asked(memcmp(y, k.c->s.data(), L)); k.now = v; put(r, v); continue; }
      bool done = false; for (int w = 0; w < 2 && k.c && !done; w++) {       // the chain moved to one of the configurations asked before
        const std::vector<int8_t>& to = w ? k.last2 : k.last; int d[2]; Value u; if ((int)to.size() != L || !memcmp(k.c->s.data(), to.data(), L)) continue;
        if (differ(L, to.data(), y, d, 2) > 2) continue;
        if (!w && k.ready) u = k.now; else if (k.ready = false, !near_value(*k.c, to.data(), k.order, u)) continue;
        if (!std::isfinite(u.l)) continue;
        k.c->accept(); step++; k.order = u.sg * sign(*k.c); k.ready = false;
        if (++k.age >= REFRESH) { std::vector<int8_t> t(to); if (!fresh(k, t.data())) break; }
        if (near_value(*k.c, y, k.order, v)) { near++; asked(memcmp(y, k.c->s.data(), L)); put(r, v); done = true; }
      }
      if (done) { k.now = v; continue; }
      full++; asked(false); if (fresh(k, y)) put(r, {k.c->logpsi(), sign(*k.c)}); else put(r, {-INFINITY, 1});
    }
  } else {
    const int64_t share = n > 2 && differ(L, &S[0], &S[L], at, 4) <= 4 && differ(L, &S[L], &S[2 * L], at, 4) <= 4 ? 2048 : 8;       // rows per thread at a time: unrelated rows are each computed from scratch
    if ((int)h->local.size() < omp_get_max_threads()) h->local.resize(omp_get_max_threads());
    #pragma omp parallel reduction(+ : full, near)
    { Kept& k = h->local[omp_get_thread_num()]; bool have = (bool)k.c; std::vector<int8_t> par(L);      // a parent from the call before still serves
      #pragma omp for schedule(dynamic, share)
      for (int64_t r = 0; r < n; r++) {
        const int8_t* y = &S[r * L]; Value v; if (have && near_value(*k.c, y, 1, v)) { near++; put(r, v); continue; }
        const int8_t* from = y;                               // majority of three neighbouring rows: their parent, if it has the right electron numbers
        int mu = 0, md = 0; for (int i = 0; i < L; i++) { mu += y[i] & 1; md += y[i] >> 1; }
        for (int back = 0; back < 2 && from == y && n >= 3; back++) {      // site by site the commonest state among the next (or previous) rows: the parent, unless the window runs into another parent's rows
          int64_t lo = back ? std::max<int64_t>(0, r - WIN + 1) : r, hi = back ? r + 1 : std::min<int64_t>(n, r + WIN); if (hi - lo < 3) continue;
          int nu = 0, nd = 0, e[2]; for (int i = 0; i < L; i++) { int c[4] = {0, 0, 0, 0}; for (int64_t q = lo; q < hi; q++) c[S[q * L + i] & 3]++; int m = 0; for (int q = 1; q < 4; q++) if (c[q] > c[m]) m = q; par[i] = m; nu += m & 1; nd += m >> 1; }
          if (nu == mu && nd == md && differ(L, par.data(), y, e, 2) <= 2) from = par.data();
        }
        full++; have = fresh(k, from); if (have) k.c->cache();
        if (have && near_value(*k.c, y, 1, v)) { put(r, v); continue; }
        full++; have = fresh(k, y); if (!have) { put(r, {-INFINITY, 1}); continue; }
        k.c->cache(); put(r, {k.c->logpsi(), sign(*k.c)});
      }
    }
  }
  h->full += full; h->step += step; h->near += near;
}
}
