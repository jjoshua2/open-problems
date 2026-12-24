#pragma once
#include "curv.hpp"
#include "load.hpp"
#include <omp.h>
#include <chrono>
struct Res {
  D n = 0, E = 0, err = 0, var = 0, acc = 0, neg = 0, spread = 0;
  V O, S, K;
  std::vector<V> cov;
  D floor;
};
struct VMC {
  const Gas& g;
  V p;
  int N3, nt, nwt;
  std::vector<WF*> w;
  std::vector<std::mt19937_64> R;
  struct Wk {
    V r;
    D l, lg;
  };
  std::vector<std::vector<Wk>> W;
  D step, E0 = 0;
  bool have = false;
  VMC(const Gas& g_, const V& p_, int seed, int nwt_ = 24)
      : g(g_), p(p_), N3(3 * g_.N), nt(omp_get_max_threads()), nwt(nwt_), w(nt), R(nt), W(nt), step(0.16) {
#pragma omp parallel
    {
      int t = omp_get_thread_num();
      w[t] = new WF(g);
      w[t]->setp(&p[0]);
      R[t].seed(1000003ull * seed + t);
      std::uniform_real_distribution<D> u;
      W[t].resize(nwt);
      for (auto& k : W[t]) {
        k.r.resize(N3);
        for (D& x : k.r) x = g.L * u(R[t]);
      }
    }
    renew(12, 40);
  }
  D moves(int t, Wk& k, int n) {
    std::normal_distribution<D> gs;
    std::uniform_real_distribution<D> u;
    static thread_local V q;
    q.resize(N3);
    D a = 0;
    for (int m = 0; m < n; m++) {
      for (int e = 0; e < N3; e++) q[e] = k.r[e] + step * gs(R[t]);
      int s;
      D l = w[t]->value(&q[0], s), lg = w[t]->lg;
      if (std::log(u(R[t])) < 2 * (l + lg - k.l - k.lg)) {
        k.r = q;
        k.l = l;
        k.lg = lg;
        a++;
      }
    }
    return a / n;
  }
  void renew(int rounds, int n) {
    for (int e = 0; e < rounds; e++) {
      D a = 0;
#pragma omp parallel reduction(+ : a)
      {
        int t = omp_get_thread_num(), s;
        w[t]->setp(&p[0]);
        for (auto& k : W[t]) {
          k.l = w[t]->value(&k.r[0], s);
          k.lg = w[t]->lg;
          a += moves(t, k, n);
        }
      }
      a /= nt * nwt;
      step *= std::min(1.5, std::max(0.6, std::sqrt(a / 0.45)));
    }
  }
  // act: parameters to differentiate; candidates follow them. nb blocks of independent walkers for cov(O,E)
  Res run(long M, const std::vector<int>& act, bool deriv, int every = 1, int nb = 16) {
    Res x;
    int na = act.size(), m = na;
    long per = std::max(1L, M / nt / nwt);
    if (!have) {
      std::vector<int> none;
      have = true;
      Res y = run(std::min(M / 4, 3000L), none, false);
      E0 = y.E * g.N;
    }
    D sw = 8.0 * g.N;
    Curv KK(deriv ? m : 1, sw);
    V S(deriv ? (size_t)m * m : 1, 0.0);
    std::vector<V> bO(nb, V(m, 0.0)), bOE(nb, V(m, 0.0));
    V bE(nb, 0.0), bw(nb, 0.0), wE, wW;
    D e2 = 0, acc = 0, neg = 0, q1 = 0, q2 = 0;
#pragma omp parallel
    {
      int t = omp_get_thread_num();
      WF& f = *w[t];
      Curv lK(deriv ? m : 1, sw);
      V lS(deriv ? (size_t)m * m : 1, 0.0), o(m);
      std::vector<V> lO(nb, V(m, 0.0)), lOE(nb, V(m, 0.0));
      V lE(nb, 0.0), lw(nb, 0.0), kE, kW;
      D l2 = 0, la = 0, ln = 0, lq = 0, lqq = 0;
      Out a, b;
      auto ev = [&](const D* q, V& o2, V& g2, D& l, int& s) {
        f.full(q, b, true, false);
        o2.resize(m);
        for (int i = 0; i < na; i++) o2[i] = b.O[act[i]];
        g2 = b.grad;
        l = b.ln;
        s = b.sign;
      };
      for (int k = 0; k < nwt; k++) {
        Wk& z = W[t][k];
        int s;
        z.l = f.value(&z.r[0], s);
        z.lg = f.lg;
        int B = (t * nwt + k) * nb / (nt * nwt);
        D eE = 0, eW = 0;
        for (long i = 0; i < per; i++) {
          la += moves(t, z, 12);
          D wt = std::exp(-2 * z.lg);
          f.full(&z.r[0], a, deriv, true);
          D E = a.el;
          eE += wt * E;
          eW += wt;
          l2 += wt * E * E;
          ln += wt * (1 + a.P < 0);
          lq += wt * (1 + a.P);
          lqq += wt * (1 + a.P) * (1 + a.P);
          if (deriv) {
            for (int j = 0; j < na; j++) o[j] = a.O[act[j]];
            for (int j = 0; j < m; j++) {
              lO[B][j] += wt * o[j];
              lOE[B][j] += wt * o[j] * E;
              D oj = wt * o[j];
              D* A = &lS[(size_t)j * m];
#pragma omp simd
              for (int l = 0; l <= j; l++) A[l] += oj * o[l];
            }
            if (i % every == 0) lK.add(ev, wt, &z.r[0], N3, o, a.grad, a.lap, a.ln, a.sign, (E - E0) * g.rs * g.rs, R[t]);
          }
        }
        lE[B] += eE;
        lw[B] += eW;
        kE.push_back(eE);
        kW.push_back(eW);
      }
#pragma omp critical
      {
        for (int B = 0; B < nb; B++) {
          bE[B] += lE[B];
          bw[B] += lw[B];
          if (deriv)
            for (int j = 0; j < m; j++) {
              bO[B][j] += lO[B][j];
              bOE[B][j] += lOE[B][j];
            }
        }
        if (deriv) {
          KK.join(lK);
          for (size_t i = 0; i < S.size(); i++) S[i] += lS[i];
        }
        e2 += l2;
        acc += la;
        neg += ln;
        q1 += lq;
        q2 += lqq;
        wE.insert(wE.end(), kE.begin(), kE.end());
        wW.insert(wW.end(), kW.begin(), kW.end());
      }
    }
    D n = 0, E = 0;
    for (int B = 0; B < nb; B++) {
      n += bw[B];
      E += bE[B];
    }
    E /= n;
    x.n = (D)per * nt * nwt;
    x.E = E / g.N;
    x.var = (e2 / n - E * E) / g.N;
    D r = 0;
    for (size_t i = 0; i < wE.size(); i++) r += std::pow(wE[i] - E * wW[i], 2);
    x.err = std::sqrt(r * wE.size() / (wE.size() - 1.0)) / n / g.N;
    E0 = E;
    x.acc = acc / x.n;
    x.neg = neg / n;
    q1 /= n;
    x.spread = std::sqrt(std::max(0.0, q2 / n - q1 * q1)) / std::fabs(q1);
    if (deriv) {
      x.O.assign(m, 0.0);
      for (int B = 0; B < nb; B++)
        for (int j = 0; j < m; j++) x.O[j] += bO[B][j] / n;
      x.K = KK.get(x.O, g.rs);
      x.S.resize((size_t)m * m);
      for (int i = 0; i < m; i++)
        for (int j = 0; j <= i; j++) x.S[(size_t)i * m + j] = x.S[(size_t)j * m + i] = S[(size_t)i * m + j] / n - x.O[i] * x.O[j];
      x.cov.assign(nb, V(m));
      for (int B = 0; B < nb; B++)
        for (int j = 0; j < m; j++) x.cov[B][j] = (bOE[B][j] - E * bO[B][j] - x.O[j] * bE[B] + x.O[j] * E * bw[B]) / n * nb;
    }
    return x;
  }
};
inline D gap(const Gas& g) {  // smallest kinetic energy of an excitation without total momentum, Ha
  std::vector<std::array<int, 4>> a;
  for (int x = -4; x <= 4; x++)
    for (int y = -4; y <= 4; y++)
      for (int z = -4; z <= 4; z++) a.push_back({x * x + y * y + z * z, x, y, z});
  std::sort(a.begin(), a.end());
  int n = g.n[0];
  D b = 2 * PI / g.L;
  return b * b * (a[n][0] - a[n - 1][0]) / g.rs / g.rs;
}
