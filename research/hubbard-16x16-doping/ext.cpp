// neighbours of configurations under one hop: ratio psi0(y)/psi0(x) (with sign) and the response amplitude c0 + c.f at x and y
#include "prf.cpp"
typedef RChain Ch;
extern "C" int neighbours(const Pars* p, const double* F, const RPar* r, const double* coef, double c0, int n, const int8_t* X, int most, double* q0, double* lp, int* count, double* R, double* Q) {
  scipy_openblas_set_num_threads64_(1); tables(); Model m; *(Pars*)&m = *p; m.prep(); const int L = p->L; int bad = 0;
  #pragma omp parallel reduction(+ : bad)
  { Ch c; c.start(&m, F, r, coef, c0);
    #pragma omp for schedule(dynamic, 1)
    for (int k = 0; k < n; k++) { const int8_t* x = X + (size_t)k * L; memcpy(c.s.data(), x, L); c.ca = false; count[k] = 0; if (!c.rebuild()) { bad++; continue; } c.cache(); c.ca = true; q0[k] = c.c0 + c.cs; lp[k] = c.logpsi(); int g = 0;
      for (int t = 0; t < 2; t++) for (int i = 0; i < L; i++) if (x[i] >> t & 1) { int done[4], nd = 0; for (int d = 0; d < 4; d++) { int j = m.nn[4 * i + d]; bool dup = false; for (int e = 0; e < nd; e++) dup |= done[e] == j; if (dup || (x[j] >> t & 1)) continue; done[nd++] = j;
        const int a = std::min(i, j), b = std::max(i, j); int8_t ya = x[a] ^ (1 << t), yb = x[b] ^ (1 << t); int jump = 0; for (int s = a + 1; s < b; s++) jump += x[s] >> t & 1; const double w = c.prepare(a, b, ya, yb); if (w == 0) continue;
        const double f = c.factor(); if (g < most) { R[(size_t)k * most + g] = w * (jump & 1 ? -1 : 1); Q[(size_t)k * most + g] = f; g++; } else bad++; } }
      count[k] = g; } }
  return bad; }
