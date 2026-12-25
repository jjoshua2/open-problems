// log psi of the response state for the QMBL verifier (python host state): batches of int8 configurations (n, 2 L), down occupations first.
// Each row is evaluated from a nearby configuration whose matrices are kept: the same row of the previous batch (Markov chains) or the
// common parent of neighbouring rows (connected configurations). A row far from both is computed from scratch. Double precision throughout.
// The bookkeeping of rows and signs follows host.cpp of the Q-10 engine.
#include "fast.cpp"
#include <memory>
#include <cstdio>
#include <cstdlib>
static inline int up(int s){return s&1;} static inline int dn(int s){return (s>>1)&1;}
struct Host { Par p; std::vector<std::vector<double>> store; std::vector<double> coef; double c0; std::vector<std::unique_ptr<Fast>> slot; std::vector<std::vector<int8_t>> last, older; std::vector<int> age, osg, ready; std::vector<std::unique_ptr<Fast>> loc; long full=0,step=0,near_=0; int refresh_every=200; };
static inline int differ(int L, const int8_t* a, const int8_t* b, int* at, int most) { int n = 0; int i = 0; for (; i + 8 <= L; i += 8) { uint64_t u, v; memcpy(&u, a + i, 8); memcpy(&v, b + i, 8); if (u != v) for (int j = i; j < i + 8; j++) if (a[j] != b[j]) { if (n < most) at[n] = j; if (++n > most) return n; } } for (; i < L; i++) if (a[i] != b[i]) { if (n < most) at[n] = i; if (++n > most) return n; } return n; }
static bool movable(int oa, int ob, int na, int nb) { return up(oa) + up(ob) == up(na) + up(nb) && dn(oa) + dn(ob) == dn(na) + dn(nb); }
struct Val { double l; int sg; };
static int csign(const Fast& c) { return c.sg0 * (c.c0 + c.cs < 0 ? -1 : 1); }
static bool near_value(Fast& c, const int8_t* y, Val& o) { int at[2]; int n = differ(c.L, c.s.data(), y, at, 2); if (n > 2 || n == 1) return false; if (n == 0) { o = {(c.lpsi0+log(fabs(c.c0+c.cs))), csign(c)}; return true; }
  if (!movable(c.s[at[0]], c.s[at[1]], y[at[0]], y[at[1]])) return false; double r = c.propose(at[0], at[1], y[at[0]], y[at[1]], false); if (r == 0) { o = {-INFINITY, 1}; return true; } double f = c.factor();
  int sg = c.sg0 * (r < 0 ? -1 : 1) * (f < 0 ? -1 : 1); o = {c.lpsi0 + log(fabs(r)) + log(fabs(f)), sg}; return true; }   // rows keep their place; the sign convention orders electrons by site
static int ordersign(const Fast& c) { int s = 1; const std::vector<int>& q = c.at; int N = q.size(); std::vector<int> rank(N); std::vector<std::pair<int, int>> v(N); for (int i = 0; i < N; i++) v[i] = {q[i], i}; std::sort(v.begin(), v.end()); for (int i = 0; i < N; i++) rank[v[i].second] = i; std::vector<char> seen(N, 0); for (int i = 0; i < N; i++) if (!seen[i]) { int l = 0, j = i; while (!seen[j]) { seen[j] = 1; j = rank[j]; l++; } if (!(l & 1)) s = -s; } return s; }
// parity of the electrons between the two sites of a move, for every spin that moved
static int hopsign(const Fast& c, const int8_t* y) { int at[2]; if (differ(c.L, c.s.data(), y, at, 2) != 2) return 1; int k = 0; for (int t = 0; t < 2; t++) if (((c.s[at[0]] ^ y[at[0]]) >> t) & 1) for (int i = at[0] + 1; i < at[1]; i++) k += (y[i] >> t) & 1; return k & 1 ? -1 : 1; }
// a configuration on (or within rounding of) a zero of the determinant has no usable inverse: its amplitude counts as zero and nothing is updated from it
static bool sound(const Fast& c) { double m = 0; for (double v : c.Q) m = std::max(m, fabs(v)); return m < 1e9; }
extern "C" {
Host* host_new(const Par* p, const double* coef, double c0) { Host* h = new Host; h->p = *p; h->c0 = c0; h->coef.assign(coef, coef + rk(p)); tables(); return h; }      // the arrays stay with Python
void host_stats(Host* h, long* o) { o[0] = h->full; o[1] = h->step; o[2] = h->near_; }
void host_logpsi(Host* h, int64_t n, const int8_t* x, double* out) {     // out (n, 2): log|psi|, phase
  scipy_openblas_set_num_threads64_(1); int L = h->p.L; std::vector<int8_t> S((size_t)n * L); int nt = omp_get_max_threads(); if ((int)h->loc.size() < nt) h->loc.resize(nt);
  const int NS = 512; if (h->slot.empty()) { h->slot.resize(NS); h->last.resize(NS); h->older.resize(NS); h->age.assign(NS, 0); h->osg.assign(NS, 1); h->ready.assign(NS, 0); }
  // rows that look like one Markov chain each: small batches; anything else goes by common parents
  bool chains = n <= NS; long full = 0, step = 0, nr = 0;
  #pragma omp parallel for schedule(static)
  for (int64_t r = 0; r < n; r++) for (int i = 0; i < L; i++) S[r * L + i] = (int8_t)(x[r * 2 * L + L + i] + 2 * x[r * 2 * L + i]);
  auto put = [&](int64_t r, Val v, int extra) { out[2 * r] = v.l; out[2 * r + 1] = v.sg * extra < 0 ? M_PI : 0.0; };
  auto fresh = [&](std::unique_ptr<Fast>& c, const int8_t* y) { if (!c) { c.reset(new Fast); c->cc = h->coef.data(); c->init(&h->p, h->coef.data(), h->c0); } memcpy(c->s.data(), y, L); return c->refresh() && sound(*c); };
  if (chains) {      // does the batch hold connected configurations of one parent instead?  rows 0..2 close to each other
    int at[4]; if (n > 2 && differ(L, &S[0], &S[L], at, 4) <= 4 && differ(L, &S[L], &S[2 * L], at, 4) <= 4) chains = false; }
  if (chains) {
    #pragma omp parallel for schedule(dynamic, 1) reduction(+ : full, step, nr)
    for (int64_t r = 0; r < n; r++) { auto& c = h->slot[r]; auto &la = h->last[r], &lb = h->older[r]; int w2[3]; auto keep = [&](const int8_t* q) { lb.swap(la); la.assign(q, q + L); }; const int8_t* y = &S[r * L]; Val v; bool ok = false;
      if (c) { ok = near_value(*c, y, v); if (ok) h->ready[r] = memcmp(c->s.data(), y, L) != 0 && std::isfinite(v.l); if (ok) { nr++; if (memcmp(c->s.data(), y, L)) keep(y); }
        else for (int w = 0; w < 2 && !ok; w++) { auto& q = w ? lb : la;                       // the chain has moved to one of the last two configurations asked for
          if (q.empty() || differ(L, q.data(), y, w2, 2) > 2 || !memcmp(c->s.data(), q.data(), L) || !(h->ready[r] && !w || near_value(*c, q.data(), v))) continue;   // the last proposal is still in the work arrays
          h->osg[r] *= hopsign(*c, q.data()); const bool low = fabs(c->ratio) < 1e-5; c->accept(); step++; h->ready[r] = 0; if (++h->age[r] >= h->refresh_every || low) { const bool good = c->refresh() && sound(*c); h->age[r] = 0; h->osg[r] = ordersign(*c); if (!good) break; }
          la.clear(); lb.clear(); ok = near_value(*c, y, v); if (ok && memcmp(c->s.data(), y, L)) { keep(y); h->ready[r] = std::isfinite(v.l); } } }
      if (!ok) { full++; h->ready[r] = 0; bool good = fresh(c, y); h->age[r] = 0; la.clear(); lb.clear(); v = {good ? (c->lpsi0+log(fabs(c->c0+c->cs))) : -INFINITY, good ? csign(*c) : 1}; if (!good) { put(r, v, 1); c.reset(); la.clear(); continue; } h->osg[r] = ordersign(*c); }
      put(r, v, h->osg[r] * hopsign(*c, y)); } }
  else {      // connected configurations: consecutive rows of one parent differ on at most four sites, so the parents' blocks are found first
    std::vector<char> cut(n, 0); cut[0] = 1;
    #pragma omp parallel for schedule(static)
    for (int64_t r = 1; r < n; r++) { int at[4]; cut[r] = differ(L, &S[(r - 1) * L], &S[r * L], at, 4) > 4; }
    std::vector<int64_t> b; for (int64_t r = 0; r < n; r++) if (cut[r]) b.push_back(r); b.push_back(n);
    if ((int)b.size() - 1 < 4 * nt) { std::vector<int64_t> q; const int64_t most = std::max<int64_t>(64, n / (4 * nt)); for (size_t k = 0; k + 1 < b.size(); k++) for (int64_t r = b[k]; r < b[k + 1]; r += most) q.push_back(r); q.push_back(n); b.swap(q); }
    #pragma omp parallel reduction(+ : full, nr)
    { auto& c = h->loc[omp_get_thread_num()]; std::vector<int8_t> par(L);
      #pragma omp for schedule(dynamic, 1)
      for (int64_t k = 0; k < (int64_t)b.size() - 1; k++) { if (b[k + 1] == b[k] + 1) { if (!c) { c.reset(new Fast); c->cc = h->coef.data(); c->init(&h->p, h->coef.data(), h->c0); } std::vector<int>& at_ = c->at; int sg; double cs; const int8_t* y = &S[b[k] * L]; place(y, L, at_.data()); const double l = eval(h->p, y, at_.data(), c->w, sg, nullptr, c->cc, &cs); full++; if (!(l > -1e299)) put(b[k], {-INFINITY, 1}, 1); else { const double f = c->c0 + cs; put(b[k], {l + log(fabs(f)), sg * (f < 0 ? -1 : 1)}, 1); } continue; }     // a configuration on its own
        bool have = false; int osg = 1; for (int64_t r = b[k]; r < b[k + 1]; r++) { const int8_t* y = &S[r * L]; Val v; if (have && near_value(*c, y, v)) { nr++; put(r, v, osg * hopsign(*c, y)); continue; }
        const int8_t* p = y; if (r + 2 < b[k + 1]) { const int8_t *a = y, *b_ = y + L, *d = y + 2 * L; for (int i = 0; i < L; i++) par[i] = a[i] == b_[i] || a[i] == d[i] ? a[i] : b_[i]; int at[2]; if (differ(L, par.data(), a, at, 2) <= 2 && differ(L, par.data(), b_, at, 2) <= 2 && differ(L, par.data(), d, at, 2) <= 2) { int nu = 0, nd = 0; for (int i = 0; i < L; i++) { nu += up(par[i]); nd += dn(par[i]); } if (nu + nd == h->p.N && nu * 2 == h->p.N) p = par.data(); } }
        full++; have = fresh(c, p); if (have) osg = ordersign(*c); if (!have || !near_value(*c, y, v)) { have = fresh(c, y); full++; if (!have) { put(r, {-INFINITY, 1}, 1); continue; } osg = ordersign(*c); v = {(c->lpsi0+log(fabs(c->c0+c->cs))), csign(*c)}; } put(r, v, osg * hopsign(*c, y)); } } } }
  h->full += full; h->step += step; h->near_ += nr; }
}
