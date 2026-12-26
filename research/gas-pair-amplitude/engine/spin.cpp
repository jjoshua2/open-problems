// How much energy does the wrong total spin of a state cost?
// usage: spin lattice nu nd rs qJ qB qS qT q3 dL params samples [seed]      (closed shells, nu = nd)
// S^2 psi (R) = nu psi(R) - sum over up i, down j of psi(R with r_i and r_j exchanged). Without its spin-2 part psi becomes psi - S^2 psi / 6, and
// the energy of that is <E_L r> / <r> over |psi|^2, r = 1 - S^2(R) / 6, because the projection commutes with H.
#include "vmc.hpp"
int main(int c, char** v) {
  Gas g;
  g.setup(v[1], atoi(v[2]), atoi(v[3]), atof(v[4]), atoi(v[5]), atoi(v[6]), atoi(v[7]), atoi(v[8]), atoi(v[9]), v[10]);
  int nu = atoi(v[2]), nd = atoi(v[3]);
  v += 2;
  c -= 2;
  V p;
  if (!load(v[9], g, p)) return 1;
  VMC q(g, p, c > 11 ? atoi(v[11]) : 11);
  long M = atol(v[10]), per = std::max(1L, M / q.nt / q.nwt);
  int nw = q.nt * q.nwt;
  std::vector<std::array<D, 6>> A(nw);
  for (auto& a : A) a.fill(0);
#pragma omp parallel
  {
    int t = omp_get_thread_num(), s;
    Out o;
    V r(3 * g.N);
    for (long m = 0; m < per; m++)
      for (int k = 0; k < q.nwt; k++) {
        auto& K = q.W[t][k];
        q.moves(t, K, q.nmv);
        q.w[t]->full(&K.r[0], o, false, true);
        D l0 = o.ln, w = std::exp(-2 * K.lg), S = nu, e = o.el / g.N;
        int s0 = o.sign;
        for (int i = 0; i < nu; i++)
          for (int j = nu; j < nu + nd; j++) {
            r = K.r;
            for (int d = 0; d < 3; d++) std::swap(r[3 * i + d], r[3 * j + d]);
            D l = q.w[t]->value(&r[0], s);
            S -= s * s0 * std::exp(l - l0);
          }
        auto& a = A[t * q.nwt + k];
        D x = 1 - S / 6;
        a[0] += w, a[1] += w * e, a[2] += w * S, a[3] += w * x, a[4] += w * x * e, a[5] += w * S * e;
      }
  }
  auto est = [&](auto f) {                                  // value and jackknife error over walkers
    std::array<D, 6> T{};
    for (auto& a : A) for (int i = 0; i < 6; i++) T[i] += a[i];
    D all = f(T), m = 0, s = 0;
    std::vector<D> x;
    for (auto& a : A) {
      auto b = T;
      for (int i = 0; i < 6; i++) b[i] -= a[i];
      x.push_back(f(b));
      m += x.back() / nw;
    }
    for (D y : x) s += (y - m) * (y - m);
    return std::pair<D, D>(all, std::sqrt(s * (nw - 1) / nw));
  };
  auto E = est([](auto& T) { return T[1] / T[0]; }), S = est([](auto& T) { return T[2] / T[0]; }), F = est([](auto& T) { return T[4] / T[3]; }),
       G = est([](auto& T) { return T[4] / T[3] - T[1] / T[0]; });
  printf("%s samples %ld E %.7f +- %.7f  <S^2> %.6f +- %.6f  spin-0 part %.7f +- %.7f  change %.2f +- %.2f e-6 per electron\n", v[9], per * nw, E.first, E.second, S.first, S.second, F.first,
         F.second, G.first * 1e6, G.second * 1e6);
}
