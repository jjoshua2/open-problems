// log psi for the QMBL verifier of  psi(x) = psi0(x) [ c0 + sum_k c_k f_k(x) + ce E0(x) ],  E0(x) = (H psi0)(x) / psi0(x):
// psi0: paired conditioned-backflow state (cbf.cpp), f_k: two-body response (prf.cpp), E0: the local energy of psi0 itself. So psi = psi0-response state + ce H psi0.
// Every row is computed from its own configuration, no state is carried from row to row. A repeated row in one call is computed once.
// Input: int8 configurations (n, 2 L), down occupations first. Double precision.
#include "prf.cpp"
#include <memory>
#include <unordered_map>
#include <string>
typedef RChain Ch;
struct Host { Model m; RPar p; const double *F = nullptr, *coef = nullptr; double c0 = 1, ce = 0; std::vector<std::vector<double>> store; std::vector<std::vector<int>> istore; std::vector<std::unique_ptr<Ch>> work; long rows = 0, done = 0; };
extern "C" {
Host* host_new(const Pars* p, const double* F, const RPar* r, const double* coef, double c0, double ce) {      // the arrays of r and coef stay with Python, the rest is copied
  Host* h = new Host; h->p = *r; h->coef = coef; h->c0 = c0; h->ce = ce; tables(); *(Pars*)&h->m = *p; Pars& q = h->m; const size_t L = p->L;
  auto keep = [&](const double*& a, size_t n) { h->store.emplace_back(a, a + n); a = h->store.back().data(); };
  auto keepi = [&](const int*& a, size_t n) { h->istore.emplace_back(a, a + n); a = h->istore.back().data(); };
  keep(q.Phi, 2 * L * p->N); keep(q.b, p->KB); keep(q.f0, 1024); keep(q.fm, 1024); keep(q.hop, 64); keep(q.kap, 40); keep(q.ja, 1024);
  keep(q.prof, L); keep(q.w, L * L); keep(q.u, L * L); keep(q.v, L * L); keepi(q.nn, 4 * L); keepi(q.nbB, L * p->KB); keepi(q.dg, 4 * L); if (q.sB) { keep(q.sB, L * p->KB); keep(q.sn, 4 * L); keep(q.sd, 4 * L); } if (F) { h->F = F; keep(h->F, 4 * L * L); } h->m.prep(); return h;
}
void host_stats(Host* h, int64_t* o) { o[0] = h->rows; o[1] = h->done; o[2] = 0; }
void host_logpsi(Host* h, int64_t n, const int8_t* x, double* out) {     // out (n, 2): log|psi|, phase
  scipy_openblas_set_num_threads64_(1); const int L = h->m.L; const int nt = omp_get_max_threads(); if ((int)h->work.size() < nt) h->work.resize(nt);
  std::unordered_map<std::string, int64_t> seen; std::vector<int64_t> todo, from(n); seen.reserve(n * 2);
  for (int64_t r = 0; r < n; r++) { auto a = seen.emplace(std::string((const char*)x + r * 2 * L, 2 * L), r); from[r] = a.first->second; if (a.second) todo.push_back(r); }
  h->rows += n; h->done += todo.size();
  #pragma omp parallel
  { auto& k = h->work[omp_get_thread_num()]; if (!k) { k.reset(new Ch); k->start(&h->m, h->F, &h->p, h->coef, h->c0); } Ch& c = *k;
    #pragma omp for schedule(dynamic, 1)
    for (int64_t t = 0; t < (int64_t)todo.size(); t++) {
      const int64_t r = todo[t]; for (int i = 0; i < L; i++) c.s[i] = (int8_t)(x[r * 2 * L + L + i] + 2 * x[r * 2 * L + i]);
      c.ca = false; double l = -INFINITY; int sg = 1;
      if (c.rebuild()) { const double cs = c.cs, l0 = c.logpsi(); const int s0 = c.sg; c.eonly = true; const double a = h->c0 + cs + (h->ce != 0 ? h->ce * c.eloc() : 0.); c.ca = false; c.eonly = false; if (a != 0) { l = l0 + log(fabs(a)); sg = a < 0 ? -s0 : s0; } }
      out[2 * r] = l; out[2 * r + 1] = sg < 0 ? M_PI : 0.0; } }
  for (int64_t r = 0; r < n; r++) if (from[r] != r) { out[2 * r] = out[2 * from[r]]; out[2 * r + 1] = out[2 * from[r] + 1]; }
}
}
