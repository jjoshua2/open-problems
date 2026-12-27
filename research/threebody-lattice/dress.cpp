// Samples psi(x) exp(l1 . O(x) + l2 . X(x)) directly: engine state times the factors of big.cpp and ext.h. Also returns every kinetic term of the dressed state.
#include "big.cpp"
#include "ext.h"
extern "C" int dress(int L, int N, int K, const int* nn, const int* nb, double U, const float* W, const double* w, const double* u, const double* v,
    const int* dg, int npl, const int* pl, const int* psh, int nsh, const double* l1, int nf, int R, const int* src, const int* cnt, const int* xnb, const int* ce, const double* wt, const int8_t* stag, int nt, const int* term, int KX, const double* l2,
    int nc, int8_t* conf, uint64_t* rng, int seeded, int ns, int thin, int8_t* oc, float* ort, double* oe, double* info) {
  Model<float> m; m.g = makelat(L, K, nn, nb, U); m.g.N = N; m.W = W; m.w = w; m.u = u; m.v = v; scipy_openblas_set_num_threads64_(1); F f{L, npl, nn, dg, pl, psh, nsh, nfeat(nsh)}; X x{L, nf, R, src, cnt, xnb, ce, wt, stag, nt, term, KX}; int bad = 0; long A = 0, Pn = 0; double worst = 0;
  #pragma omp parallel reduction(+ : bad, A, Pn) reduction(max : worst)
  { Chain<float> c; c.init(&m); Work k; k.V.resize((size_t)L * nf); k.dV.assign((size_t)L * nf, 0.); k.d.resize(KX); k.in.assign(L, 0); k.tmp.resize(nt); k.base.resize((size_t)L * nt); for (int q = 0; q < nt; q++) { k.f1.push_back(term[4 * q + 1]); k.g1.push_back(term[4 * q + 2]); k.bq.push_back(term[4 * q] == 0); } std::vector<double> d(f.K);
    auto fields = [&]() { x.V(c.s.data(), k.V.data()); for (int i = 0; i < L; i++) for (int q = 0; q < nt; q++) k.base[(size_t)i * nt + q] = k.V[(size_t)i * nf + k.f1[q]] * k.V[(size_t)i * nf + k.g1[q]]; };
    auto dJ = [&](int a, int b, int na, int nb_) { f.delta(c.s.data(), a, b, na, nb_, d.data()); double z = 0; for (int q = 0; q < f.K; q++) z += l1[q] * d[q]; delta(x, c.s.data(), k, a, b, na, nb_); for (int q = 0; q < KX; q++) z += l2[q] * k.d[q]; return z; };
    auto commit = [&](int a, int b, int na, int nb_) { for (int e = 0; e < 2; e++) { int j = e ? b : a, n = e ? nb_ : na; for (int q = 0; q < nf; q++) { double dA = x.A(q, n, j) - x.A(q, c.s[j], j); if (dA != 0) for (int z = 0; z < cnt[q]; z++) k.V[(size_t)ce[((size_t)q * L + j) * R + z] * nf + q] += wt[q * R + z] * dA; } } for (int i : k.t) for (int q = 0; q < nt; q++) k.base[(size_t)i * nt + q] = k.V[(size_t)i * nf + k.f1[q]] * k.V[(size_t)i * nf + k.g1[q]]; };
    #pragma omp for schedule(dynamic, 1)
    for (int z = 0; z < nc; z++) { memcpy(c.s.data(), conf + (size_t)z * L, L); if (seeded) memcpy(c.r.s, rng + 4 * z, 32); else c.r.seed(rng[4 * z]); if (!c.refresh()) { bad++; continue; } fields();
      for (int q = 0; q < ns; q++) { for (int b_ = 0; b_ < thin; b_++) { for (int y = 0; y < L; y++) { double cc = c.r.uni(); int a = c.r.below(L), b, na, nb_;
            if (cc < .45) { b = cc < .35 ? nn[4 * a + c.r.below(4)] : (a + 1 + c.r.below(L - 1)) % L; na = c.s[b]; nb_ = c.s[a]; if (na == nb_) continue; } else { b = nn[4 * a + c.r.below(4)]; int bit = 1 + c.r.below(2); if (!((c.s[a] ^ c.s[b]) & bit)) continue; na = c.s[a] ^ bit; nb_ = c.s[b] ^ bit; }
            Pn++; double ra = c.prepare(a, b, na, nb_), uu = c.r.uni(); if (uu > ra * ra * 1e4) continue; double j = dJ(a, b, na, nb_); if (uu < ra * ra * exp(2 * j)) { commit(a, b, na, nb_); c.accept(); A++; } }
          if (b_ % 2 == 1 || b_ == thin - 1) { double o = c.ld + c.lj; if (!c.refresh()) { bad++; break; } worst = std::max(worst, fabs(o - c.ld - c.lj)); std::vector<double> V0 = k.V; fields(); for (size_t y = 0; y < V0.size(); y++) worst = std::max(worst, fabs(V0[y] - k.V[y])); } }
        size_t o = (size_t)q * nc + z; int8_t* s = c.s.data(); memcpy(oc + o * L, s, L); float* rt = ort + o * 8 * L; memset(rt, 0, 32 * L); double e = 0; for (int i = 0; i < L; i++) e += U * (s[i] == 3);
        for (int i = 0; i < L; i++) for (int y = 0; y < 8; y++) { int j = nn[4 * i + y / 2], bit = 1 + y % 2; if (!(s[i] & bit) || (s[j] & bit)) continue; double ra = c.prepare(i, j, s[i] ^ bit, s[j] ^ bit) * exp(dJ(i, j, s[i] ^ bit, s[j] ^ bit)); rt[8 * i + y] = bit == 1 ? -ra : ra; e += rt[8 * i + y]; }
        oe[o] = e; }
      memcpy(conf + (size_t)z * L, c.s.data(), L); memcpy(rng + 4 * z, c.r.s, 32); } }
  info[0] = Pn ? (double)A / Pn : 0; info[1] = worst; info[2] = bad; return bad; }
