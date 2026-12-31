#pragma once
#include "curv.hpp"
#include "load.hpp"
#include <omp.h>
#include <chrono>
struct Res {
  D n = 0, E = 0, err = 0, var = 0, acc = 0, neg = 0, spread = 0;
  V O, S, K;
  std::vector<V> cov;
  V Sh[2], Kh[2];
};  // Sh, Kh: the same from the two halves of the walkers
struct VMC {
  const Gas& g;
  V p;
  int N3, nt, nwt;
  std::vector<WF*> w;
  int nmv;
  std::vector<std::mt19937_64> R;
  struct Wk {
    V r;
    D l, lg;
  };
  std::vector<std::vector<Wk>> W;
  D step, E0 = 0, swN = 8;
  bool have = false, fullK = true;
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
        for (int e = 0; e < N3; e++) k.r[e] = e % 3 < g.dim ? g.L * u(R[t]) : 0;
      }
    }
    nmv = std::max(12, 2 * g.N / 3);
    renew(g.N > 20 ? 20 : 12, g.N > 20 ? 60 : 40);
  }
  D moves(int t, Wk& k, int n) {
    std::normal_distribution<D> gs;
    std::uniform_real_distribution<D> u;
    static thread_local V q;
    q.resize(N3);
    D a = 0;
    for (int m = 0; m < n; m++) {
      for (int e = 0; e < N3; e++) q[e] = k.r[e] + (e % 3 < g.dim ? step * gs(R[t]) : 0);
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
  Res run(long M, const std::vector<int>& act, bool deriv, int every = 1, int nb = 16) {
    std::vector<Mode> m;
    for (int i : act) m.push_back({{i, 1.0}});
    return run(M, m, deriv, every, nb);
  }
  // act: changes of the state to differentiate. nb blocks of independent walkers for cov(O,E)
  Res run(long M, const std::vector<Mode>& act, bool deriv, int every = 1, int nb = 16) {
    Res x;
    int na = act.size(), m = na;
    long per = std::max(1L, M / nt / nwt);
    if (!have) {
      std::vector<int> none;
      have = true;
      Res y = run(std::min(M / 4, 3000L), none, false);
      E0 = y.E * g.N;
    }
    D sw = swN * g.N;
    std::vector<Curv> KK(2, Curv(deriv ? m : 1, sw));
    std::vector<V> S(2, V(deriv ? (size_t)m * m : 1, 0.0));
    std::vector<V> bO(nb, V(m, 0.0)), bOE(nb, V(m, 0.0));
    V bE(nb, 0.0), bw(nb, 0.0), wE, wW;
    D e2 = 0, acc = 0, neg = 0, q1 = 0, q2 = 0;
#pragma omp parallel
    {
      int t = omp_get_thread_num();
      WF& f = *w[t];
      std::vector<Curv> lK(2, Curv(deriv ? m : 1, sw));
      lK[0].full = lK[1].full = fullK;
      lK[0].flat = lK[1].flat = g.dim == 2;
      std::vector<V> lS(2, V(deriv ? (size_t)m * m : 1, 0.0));
      V o(m);
      std::vector<V> lO(nb, V(m, 0.0)), lOE(nb, V(m, 0.0));
      V lE(nb, 0.0), lw(nb, 0.0), kE, kW;
      D l2 = 0, la = 0, ln = 0, lq = 0, lqq = 0;
      Out a, b;
      auto take = [&](const V& O, V& x) {
        for (int i = 0; i < na; i++) {
          x[i] = 0;
          for (auto& c : act[i]) x[i] += c.second * O[c.first];
        }
      };
      auto ev = [&](const D* q, V& o2, V& g2, D& l, int& s) {
        f.full(q, b, true, false);
        o2.resize(m);
        take(b.O, o2);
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
        int hf = B >= nb / 2;
        D eE = 0, eW = 0;
        for (long i = 0; i < per; i++) {
          la += moves(t, z, nmv);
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
            take(a.O, o);
            for (int j = 0; j < m; j++) {
              lO[B][j] += wt * o[j];
              lOE[B][j] += wt * o[j] * E;
              D oj = wt * o[j];
              D* A = &lS[hf][(size_t)j * m];
#pragma omp simd
              for (int l = 0; l <= j; l++) A[l] += oj * o[l];
            }
            if (i % every == 0) lK[hf].add(ev, wt, &z.r[0], N3, o, a.grad, a.lap, a.ln, a.sign, (E - E0) * g.rs * g.rs, R[t]);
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
        if (deriv)
          for (int z = 0; z < 2; z++) {
            KK[z].join(lK[z]);
            for (size_t i = 0; i < S[z].size(); i++) S[z][i] += lS[z][i];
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
      for (int z = 0; z < 2; z++) {
        x.Kh[z] = KK[z].get(x.O, g.rs);
        D w = 0;
        for (int B = z * nb / 2; B < (z + 1) * nb / 2; B++) w += bw[B];
        V a(m, 0.0);
        for (int B = z * nb / 2; B < (z + 1) * nb / 2; B++)
          for (int j = 0; j < m; j++) a[j] += bO[B][j] / w;
        x.Sh[z].resize((size_t)m * m);
        for (int i = 0; i < m; i++)
          for (int j = 0; j <= i; j++)
            x.Sh[z][(size_t)i * m + j] = x.Sh[z][(size_t)j * m + i] = S[z][(size_t)i * m + j] / w - a[i] * x.O[j] - x.O[i] * a[j] + x.O[i] * x.O[j];
      }
      x.K = x.Kh[0];
      x.S = x.Sh[0];
      for (size_t i = 0; i < x.K.size(); i++) x.K[i] = .5 * (x.Kh[0][i] + x.Kh[1][i]), x.S[i] = .5 * (x.Sh[0][i] + x.Sh[1][i]);
      x.cov.assign(nb, V(m));
      for (int B = 0; B < nb; B++)
        for (int j = 0; j < m; j++) x.cov[B][j] = (bOE[B][j] - E * bO[B][j] - x.O[j] * bE[B] + x.O[j] * E * bw[B]) / n * nb;
    }
    return x;
  }
  // energies E(s)-E(0) per electron of the states p+s*dp, all measured on the walk of p, with errors from blocks of walkers. With delta = psi_s-psi:
  // E(s)-E = [2<delta|H-E|psi> + <delta|H-E|delta>]/<psi_s|psi_s>, which has no noise of first order in the change of the local energy
  struct Line {
    V dE, err, ov, dd;
  };  // dd: <delta|H-E|delta> alone, per electron
  Line line(const V& dp, const V& ss, long M, int nb = 16) {
    if (!have) {
      std::vector<int> none;
      Res y = run(std::min(M / 2, 3000L), none, false);
      have = true;
      E0 = y.E * g.N;
    }
    int ns = ss.size();
    long per = std::max(1L, M / nt / nwt);
    std::vector<V> sA(ns + 1, V(nb, 0.0)), sB = sA, sW = sA, sR = sA, sD = sA;
    V sE(nb, 0.0), sN(nb, 0.0);
#pragma omp parallel
    {
      int t = omp_get_thread_num();
      std::vector<WF*> f(ns + 1);
      std::vector<V> q(ns + 1, p);
      for (int k = 0; k <= ns; k++) {
        if (k)
          for (size_t i = 0; i < p.size(); i++) q[k][i] += ss[k - 1] * dp[i];
        f[k] = new WF(g);
        f[k]->setp(&q[k][0]);
      }
      Out a;
      std::vector<V> lA(ns + 1, V(nb, 0.0)), lB = lA, lW = lA, lR = lA, lD = lA;
      V lE(nb, 0.0), lN(nb, 0.0);
      for (int k = 0; k < nwt; k++) {
        Wk& z = W[t][k];
        int s, s0 = 1;
        z.l = f[0]->value(&z.r[0], s);
        z.lg = f[0]->lg;
        int B = (t * nwt + k) * nb / (nt * nwt);
        for (long i = 0; i < per; i++) {
          moves(t, z, nmv);
          D wt = std::exp(-2 * z.lg), l0 = 0, e0 = 0;
          for (int j = 0; j <= ns; j++) {
            f[j]->full(&z.r[0], a, false, true);
            if (!j) {
              l0 = a.ln;
              s0 = a.sign;
              e0 = a.el;
              lE[B] += wt * e0;
              lN[B] += wt;
              continue;
            }
            D x = std::exp(a.ln - l0) * (a.sign == s0 ? 1 : -1);
            lA[j][B] += wt * (x - 1) * (e0 + x * a.el);
            lB[j][B] += wt * (x * x - 1);
            lW[j][B] += wt * x * x;
            lR[j][B] += wt * x;
            lD[j][B] += wt * ((x - 1) * (x * a.el - e0) - (x - 1) * (x - 1) * E0);
          }
        }
      }
#pragma omp critical
      for (int B = 0; B < nb; B++) {
        sE[B] += lE[B];
        sN[B] += lN[B];
        for (int j = 1; j <= ns; j++) {
          sA[j][B] += lA[j][B];
          sB[j][B] += lB[j][B];
          sW[j][B] += lW[j][B];
          sR[j][B] += lR[j][B];
          sD[j][B] += lD[j][B];
        }
      }
      for (auto* x : f) delete x;
    }
    Line L;
    auto e = [&](int j, int out) {
      D E = 0, n = 0, a = 0, b = 0, w = 0;
      for (int B = 0; B < nb; B++)
        if (B != out) E += sE[B], n += sN[B], a += sA[j][B], b += sB[j][B], w += sW[j][B];
      return (a - E / n * b) / w / g.N;
    };
    for (int j = 1; j <= ns; j++) {
      D v = 0, m = 0;
      V J(nb);
      for (int B = 0; B < nb; B++) m += (J[B] = e(j, B)) / nb;
      for (D x : J) v += (x - m) * (x - m);
      L.dE.push_back(e(j, -1));
      L.err.push_back(std::sqrt(v * (nb - 1) / nb));
      D a = 0, b = 0, c = 0;
      for (int B = 0; B < nb; B++) a += sR[j][B], b += sW[j][B], c += sN[B];
      L.ov.push_back(1 - a * a / b / c);
      D d = 0;
      for (int B = 0; B < nb; B++) d += sD[j][B];
      L.dd.push_back(d / b / g.N);
    }
    return L;
  }
};
