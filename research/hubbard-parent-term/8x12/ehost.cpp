// log psi for the QMBL verifier of  psi(x) = psi0(x) [ c0 + sum_k c_k f_k(x) + ce E0(x) ],  E0(x) = (H psi0)(x) / psi0(x):
// psi0: paired conditioned-backflow state (cbf.cpp), f_k: two-body response (prf.cpp), E0: the local energy of psi0 itself. So psi = psi0-response state + ce H psi0.
// The rows of a small call of unrelated configurations are taken for Markov chains, whose matrices are kept (chains). Rows of a larger call that are all one hop away from a common configuration are computed together (group), every other row from its own configuration. A repeated row in one call is computed once.
// Input: int8 configurations (n, 2 L), down occupations first. Double precision.
#include "prf.cpp"
#include "hop.h"
#include <memory>
#include <algorithm>
#include <omp.h>
#include <unordered_map>
#include <string>
typedef RChain Ch;
struct Kept { std::unique_ptr<Ch> c; std::vector<int8_t> last; int age = 0, order = 1; };      // the matrices of one chain; order: sign of the electrons' order in c against the order by site
struct Group; struct Host { ~Host(); std::vector<Kept> slot; std::vector<std::unique_ptr<PChain<double>>> tmp; long steps = 0; std::vector<std::unique_ptr<Group>> grp; std::vector<std::unique_ptr<Ch>> cen; Model m; RPar p; const double *F = nullptr, *coef = nullptr; double c0 = 1, ce = 0; std::vector<std::vector<double>> store; std::vector<std::vector<int>> istore; std::vector<std::unique_ptr<Ch>> work; std::vector<std::unique_ptr<PChain<double>>> par; long rows = 0, done = 0, grouped = 0; };
static void copy(PChain<double>& q, const Ch& c) {      // the configuration and its matrices are taken over from c, whose Omega is the upper left part of its larger matrix
  q.s = c.s; q.at = c.at; q.idx = c.idx; q.code[0] = c.code[0]; q.code[1] = c.code[1]; q.E = c.E; q.fq = c.fq; q.fs = c.fs; q.fp = c.fp; q.lj = c.lj; q.lpf = c.lpf; q.sg = c.sg;
  for (int i = 0; i < q.D; i++) memcpy(&q.Om[(size_t)i * q.D], &c.Om[(size_t)i * c.DW], sizeof(double) * q.D); }
static double own(PChain<double>& q) {      // (H psi0)(x) / psi0(x)
  const Model& m = *q.m; const int L = q.L; q.cache2(); q.ca = true; double e = 0; for (int i = 0; i < L; i++) if (q.s[i] == 3) e += m.U;
  for (int far = 0; far < (m.t2 != 0 ? 2 : 1); far++) for (int i = 0; i < L; i++) for (int d = 0; d < 4; d++) { const int j = (far ? m.dg : m.nn)[4 * i + d]; for (int bit = 1; bit <= 2; bit++) if ((q.s[i] & bit) && !(q.s[j] & bit)) e -= (far ? m.t2 * m.sd[4 * i + d] : m.sn[4 * i + d]) * q.hop(i, j, q.s[i] ^ bit, q.s[j] ^ bit); }
  q.ca = false; return e; }
static double parent(PChain<double>& q, const Ch& c) { copy(q, c); return own(q); }
static double diag(const Model& m, const std::vector<int8_t>& s) { double e = 0; for (int i = 0; i < m.L; i++) if (s[i] == 3) e += m.U; return e; }
// All rows of a group are one hop away from a common configuration x, as in the verifier's local energies. Everything is then written over psi0(x): a configuration x'' two hops from x is
// reached through two or more of the rows and its amplitude is computed once, and the matrices of a row come from those of x by one update. Same numbers as from scratch up to rounding.
struct Seen { std::vector<uint64_t> k; std::vector<double> v; static const size_t M = (1 << 21) - 1; void clear() { k.assign(M + 1, 0); v.resize(M + 1); } size_t at(uint64_t h) const { size_t p = h & M; while (k[p] && k[p] != h) p = (p + 1) & M; return p; } };
static uint64_t zob(uint64_t z) { z = (z + 1) * 0x9E3779B97F4A7C15ull; z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27)) * 0x94D049BB133111EBull; return z ^ (z >> 31); }
static int between(const std::vector<int8_t>& s, int bit, int i, int j) { int n = 0; for (int k = std::min(i, j) + 1; k < std::max(i, j); k++) n += (s[k] & bit) != 0; return n & 1 ? -1 : 1; }      // sign of putting the moved electron back into the order of the sites
struct Group { Ch* c; PChain<double> b, q; Seen t; bool made = false; long used = 0; };
Host::~Host() {}
// Markov chains: row r of a small call is chain r. Its matrices are kept from call to call, and a proposal one move away gets its amplitude and its own matrices by an update.
static const int SLOTS = 128, REFRESH = 40; static const double SMALL = 0.1;      // accepted moves between recomputations; a move that shrinks the amplitude more than this is followed by one, as updates lose digits there
static int order_sign(const Ch& c) { int n = 0; for (int i = 0; i < c.N; i++) for (int j = 0; j < i; j++) n += c.at[j] > c.at[i]; return n & 1 ? -1 : 1; }
struct Value { double l; int sg; };
static bool near_value(const Host* h, Ch& c, PChain<double>& q, const int8_t* y, int order, bool whole, Value& o) {      // whole: with the own-energy term, else only c.ratio and the new matrices for take() are wanted
  int at[3], n = 0; for (int i = 0; i < c.L; i++) if (c.s[i] != y[i]) { if (n == 2) return false; at[n++] = i; } c.ca = false;
  auto val = [&](double l, int sg, double cs) { const double a = h->c0 + cs + (whole ? h->ce * own(q) : 0.); o = {a == 0 ? -INFINITY : l + log(fabs(a)), a < 0 ? -sg : sg}; };
  if (n == 0) { if (whole) copy(q, c); val(c.logpsi(), c.sg * order, c.cs); return true; } if (n != 2) return false;
  const int a = at[0], b = at[1], xa = c.s[a], xb = c.s[b], ya = y[a], yb = y[b]; if ((xa & 1) + (xb & 1) != (ya & 1) + (yb & 1) || (xa >> 1) + (xb >> 1) != (ya >> 1) + (yb >> 1)) return false;
  const double r = c.prepare(a, b, ya, yb); if (whole && !(fabs(c.ratio) > 1e-3)) return false; c.factor(); if (!whole) { o = {0, 1}; return r != 0; }
  int jumped = 0; for (int t = 0; t < 2; t++) if ((xa ^ ya) >> t & 1) for (int i = a + 1; i < b; i++) jumped += y[i] >> t & 1;
  copy(q, c); q.prepare(a, b, ya, yb); q.accept(); val(c.logpsi() + c.dj + log(fabs(c.ratio)), c.sg * order * (r < 0 ? -1 : 1) * (jumped & 1 ? -1 : 1), c.csn); return true; }
static void chains(Host* h, int64_t n, const std::vector<int8_t>& S, double* out) {
  const int L = h->m.L; if (h->slot.empty()) h->slot.resize(SLOTS); if ((int)h->tmp.size() < omp_get_max_threads()) h->tmp.resize(omp_get_max_threads()); long steps = 0;
  auto put = [&](int64_t r, Value v) { out[2 * r] = v.l; out[2 * r + 1] = v.sg < 0 ? M_PI : 0.0; };
  auto fresh = [&](Kept& k, const int8_t* y) { if (!k.c) { k.c.reset(new Ch); k.c->start(&h->m, h->F, &h->p, h->coef, h->c0); } Ch& c = *k.c; memcpy(c.s.data(), y, L); c.ca = false; k.age = 0; k.order = 1; if (c.rebuild()) return true; k.c.reset(); return false; };
  #pragma omp parallel for schedule(dynamic, 1) reduction(+ : steps)
  for (int64_t r = 0; r < n; r++) {
    Kept& k = h->slot[r]; auto& t = h->tmp[omp_get_thread_num()]; if (!t) { t.reset(new PChain<double>); t->init(&h->m, h->F); } const int8_t* y = &S[r * L]; Value v; bool ok = false;
    if (k.c) { int n1 = 0, n2 = 0; for (int i = 0; i < L; i++) { n1 += y[i] != k.c->s[i]; n2 += y[i] != k.last[i]; }
      if (n1 > 2 && n2 <= 2 && near_value(h, *k.c, *t, k.last.data(), k.order, false, v)) {      // the chain has moved to the configuration asked last
        const bool lossy = !(fabs(k.c->ratio) > SMALL); k.c->take(); steps++; if (++k.age >= REFRESH || lossy) fresh(k, k.last.data()); else k.order = order_sign(*k.c); }
      ok = k.c && near_value(h, *k.c, *t, y, k.order, true, v); }
    if (!ok) { if (fresh(k, y)) near_value(h, *k.c, *t, y, k.order, true, v); else v = {-INFINITY, 1}; }
    k.last.assign(y, y + L); put(r, v); }
  h->steps += steps; }
template <class S> static bool group(Host* h, Group& g, Ch& c, const std::vector<int8_t>& x, const std::vector<int64_t>& rows, S spins, double* out) {
  const Model& m = h->m; const int L = m.L; if (!g.made) { g.b.init(&m, h->F); g.q.init(&m, h->F); g.made = true; } PChain<double>&b = g.b, &q = g.q; c.s = x; c.ca = false; if (!c.rebuild()) return false;
  const double lx = c.logpsi(); const int sx = c.sg; b.s = c.s; b.at = c.at; b.idx = c.idx; b.code[0] = c.code[0]; b.code[1] = c.code[1]; b.E = c.E; b.fq = c.fq; b.fs = c.fs; b.fp = c.fp; b.lj = c.lj; b.lpf = c.lpf; b.sg = c.sg; for (int i = 0; i < b.D; i++) memcpy(&b.Om[(size_t)i * b.D], &c.Om[(size_t)i * c.DW], sizeof(double) * b.D);
  g.t.clear(); uint64_t hx = 88172645463325252ull; for (int i = 0; i < L; i++) for (int e = 1; e <= 2; e++) if (x[i] & e) hx ^= zob(2 * i + e); size_t p0 = g.t.at(hx); g.t.k[p0] = hx; g.t.v[p0] = 1; std::vector<int8_t> y(L);
  for (int64_t r : rows) {
    spins(r, y); int i = -1, j = -1, bit = 0; for (int k = 0; k < L; k++) if (y[k] != x[k]) { bit = y[k] ^ x[k]; (x[k] & bit ? i : j) = k; } double ry = 1, cs = c.cs; q.s = b.s; q.at = b.at; q.idx = b.idx; q.code[0] = b.code[0]; q.code[1] = b.code[1]; q.E = b.E; q.fq = b.fq; q.fs = b.fs; q.fp = b.fp; q.lj = b.lj; q.lpf = b.lpf; q.sg = b.sg; uint64_t hy = hx; bool own = false;
    if (bit) { const int sg = between(x, bit, i, j); const double v = c.prepare(i, j, y[i], y[j]); hy ^= zob(2 * i + bit) ^ zob(2 * j + bit);
      if (!(fabs(c.ratio) > 1e-3)) own = true;                 // next to a zero of psi0 the update loses digits: this row from scratch
      else { cs = c.factor() - c.c0; ry = v * sg; q.Om = b.Om; q.prepare(i, j, y[i], y[j]); q.accept(); } } else q.Om = b.Om;
    double l0 = lx; int s0 = sx;
    if (own) { q.s = y; Ch& d = *g.c; d.s = y; d.ca = false; if (!d.rebuild()) { out[2 * r] = -INFINITY; out[2 * r + 1] = 0; continue; } cs = d.cs; l0 = d.logpsi(); s0 = d.sg; const double a = h->c0 + cs + h->ce * parent(q, d); out[2 * r] = a != 0 ? l0 + log(fabs(a)) : -INFINITY; out[2 * r + 1] = (a < 0 ? -s0 : s0) < 0 ? M_PI : 0; continue; }
    q.cache2(); q.ca = true; double e = 0;                      // e = sum of H(y, z) psi0(z) / psi0(x) over the hops
    for (int far = 0; far < (m.t2 != 0 ? 2 : 1); far++) for (int a = 0; a < L; a++) for (int d = 0; d < 4; d++) { const int z = (far ? m.dg : m.nn)[4 * a + d]; for (int e_ = 1; e_ <= 2; e_++) if ((y[a] & e_) && !(y[z] & e_)) {
      const uint64_t hz = hy ^ zob(2 * a + e_) ^ zob(2 * z + e_); const size_t p = g.t.at(hz); const int sg = between(y, e_, a, z); if (!g.t.k[p]) { g.t.k[p] = hz; g.t.v[p] = ry * sg * q.hop(a, z, y[a] ^ e_, y[z] ^ e_); g.used++; }
      e -= (far ? m.t2 * m.sd[4 * a + d] : m.sn[4 * a + d]) * sg * g.t.v[p]; } }
    q.ca = false; const double v = ry * (h->c0 + cs + h->ce * diag(m, y)) + h->ce * e; out[2 * r] = v != 0 ? l0 + log(fabs(v)) : -INFINITY; out[2 * r + 1] = (v < 0 ? -s0 : s0) < 0 ? M_PI : 0; }
  return true; }
extern "C" {
Host* host_new(const Pars* p, const double* F, const RPar* r, const double* coef, double c0, double ce) {      // the arrays of r and coef stay with Python, the rest is copied
  Host* h = new Host; h->p = *r; h->coef = coef; h->c0 = c0; h->ce = ce; tables(); *(Pars*)&h->m = *p; Pars& q = h->m; const size_t L = p->L;
  auto keep = [&](const double*& a, size_t n) { h->store.emplace_back(a, a + n); a = h->store.back().data(); };
  auto keepi = [&](const int*& a, size_t n) { h->istore.emplace_back(a, a + n); a = h->istore.back().data(); };
  keep(q.Phi, 2 * L * p->N); keep(q.b, p->KB); keep(q.f0, 1024); keep(q.fm, 1024); keep(q.hop, 64); keep(q.kap, 40); keep(q.ja, 1024);
  keep(q.prof, L); keep(q.w, L * L); keep(q.u, L * L); keep(q.v, L * L); keepi(q.nn, 4 * L); keepi(q.nbB, L * p->KB); keepi(q.dg, 4 * L); if (q.sB) { keep(q.sB, L * p->KB); keep(q.sn, 4 * L); keep(q.sd, 4 * L); } if (F) { h->F = F; keep(h->F, 4 * L * L); } h->m.prep(); return h;
}
void host_stats(Host* h, int64_t* o) { o[0] = h->rows; o[1] = h->done; o[2] = h->grouped; }
void host_logpsi(Host* h, int64_t n, const int8_t* x, double* out) {     // out (n, 2): log|psi|, phase
  scipy_openblas_set_num_threads64_(1); const int L = h->m.L; const int nt = omp_get_max_threads(); if ((int)h->work.size() < nt) { h->work.resize(nt); h->par.resize(nt); h->cen.resize(nt); }
  if (n >= 2 && n <= SLOTS) { std::vector<int8_t> S((size_t)n * L); for (int64_t r = 0; r < n; r++) for (int i = 0; i < L; i++) S[r * L + i] = (int8_t)(x[r * 2 * L + L + i] + 2 * x[r * 2 * L + i]);
    int close = 0; for (int64_t r = 1; r < n; r++) { int d = 0; for (int i = 0; i < L; i++) d += S[r * L + i] != S[(r - 1) * L + i]; close += d <= 4; } if (2 * close < n) { h->rows += n; h->done += n; chains(h, n, S, out); return; } }
  std::unordered_map<std::string, int64_t> seen; std::vector<int64_t> todo, from(n); seen.reserve(n * 2);
  for (int64_t r = 0; r < n; r++) { auto a = seen.emplace(std::string((const char*)x + r * 2 * L, 2 * L), r); from[r] = a.first->second; if (a.second) todo.push_back(r); }
  h->rows += n; h->done += todo.size();
  // groups of rows around one configuration: the majority of the next rows, site by site, is tried as their centre
  auto spin = [&](int64_t r, std::vector<int8_t>& s) { for (int i = 0; i < L; i++) s[i] = (int8_t)(x[r * 2 * L + L + i] + 2 * x[r * 2 * L + i]); }; std::vector<std::vector<int64_t>> gr; std::vector<std::vector<int8_t>> gx; std::vector<int64_t> rest;
  auto near = [&](const std::vector<int8_t>& c, const std::vector<int8_t>& y) { int n = 0, f = 0, t = 0; for (int i = 0; i < L; i++) if (c[i] != y[i]) { const int d = c[i] ^ y[i]; if (d == 3 || (f && d != f) || ++n > 2) return false; f = d; t += c[i] & d ? 1 : -1; } return n == 0 || (n == 2 && t == 0); };
  { std::vector<std::vector<int8_t>> S(todo.size(), std::vector<int8_t>(L)); for (size_t t = 0; t < todo.size(); t++) spin(todo[t], S[t]); size_t t = 0; const size_t W = 24;
    while (t < todo.size()) { const size_t e = std::min(todo.size(), t + W); std::vector<int8_t> c(L); if (h->ce != 0 && e - t >= 8) for (int i = 0; i < L; i++) { int n[4] = {0, 0, 0, 0}; for (size_t u = t; u < e; u++) n[S[u][i]]++; c[i] = (int8_t)(std::max_element(n, n + 4) - n); }
      size_t u = t; if (h->ce != 0 && e - t >= 8) while (u < todo.size() && near(c, S[u])) u++; if (u - t >= 8) { gx.push_back(c); gr.emplace_back(todo.begin() + t, todo.begin() + u); t = u; } else rest.push_back(todo[t++]); } }
  if ((int)h->grp.size() < nt) h->grp.resize(nt); std::vector<char> bad(gr.size(), 0);
  #pragma omp parallel num_threads(nt)
  { const int me = omp_get_thread_num(); auto& k = h->work[me]; if (!k) { k.reset(new Ch); k->start(&h->m, h->F, &h->p, h->coef, h->c0); }
    #pragma omp for schedule(dynamic, 1)
    for (size_t t = 0; t < gr.size(); t++) { auto& g = h->grp[me]; if (!g) { g.reset(new Group); g->c = k.get(); } auto& k3 = h->cen[me]; if (!k3) { k3.reset(new Ch); k3->start(&h->m, h->F, &h->p, h->coef, h->c0); } if (!group(h, *g, *k3, gx[t], gr[t], spin, out)) bad[t] = 1; } }
  for (size_t t = 0; t < gr.size(); t++) if (bad[t]) rest.insert(rest.end(), gr[t].begin(), gr[t].end()); h->grouped += (long)(todo.size() - rest.size()); todo.swap(rest);
  #pragma omp parallel
  { auto& k = h->work[omp_get_thread_num()]; if (!k) { k.reset(new Ch); k->start(&h->m, h->F, &h->p, h->coef, h->c0); } Ch& c = *k; auto& k2 = h->par[omp_get_thread_num()]; if (!k2) { k2.reset(new PChain<double>); k2->init(&h->m, h->F); } PChain<double>& e0 = *k2;
    #pragma omp for schedule(dynamic, 1)
    for (int64_t t = 0; t < (int64_t)todo.size(); t++) {
      const int64_t r = todo[t]; for (int i = 0; i < L; i++) c.s[i] = (int8_t)(x[r * 2 * L + L + i] + 2 * x[r * 2 * L + i]);
      c.ca = false; double l = -INFINITY; int sg = 1;
      if (c.rebuild()) { const double cs = c.cs, l0 = c.logpsi(); const int s0 = c.sg; const double a = h->c0 + cs + (h->ce != 0 ? h->ce * parent(e0, c) : 0.); if (a != 0) { l = l0 + log(fabs(a)); sg = a < 0 ? -s0 : s0; } }
      out[2 * r] = l; out[2 * r + 1] = sg < 0 ? M_PI : 0.0; } }
  for (int64_t r = 0; r < n; r++) if (from[r] != r) { out[2 * r] = out[2 * from[r]]; out[2 * r + 1] = out[2 * from[r] + 1]; }
}
}
