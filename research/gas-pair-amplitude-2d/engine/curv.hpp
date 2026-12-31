#pragma once
#include "full.hpp"
#include <functional>
// Curvature of the energy, K_ij = <psi_i|H-E|psi_j>. Far from the zeros of psi: 1/2 <grad O_i . grad O_j>, which has little noise.
// Close to them grad O ~ 1/x^2 and that form has no finite mean, so there: 1/2 <(grad psi_i/psi).(grad psi_j/psi)> + <O_i O_j (V-E)>.
// A smooth switch c joins the two; the term with grad c makes the sum exact (up to <O_i O_j (E_L-E)> far from the zeros, which is small).
struct Curv {
  int na;
  V K, cA, sO, a, d, A;
  D ss = 0, cu = 0, n = 0, a2;
  bool full = true, flat = false;  // flat: 2D gas, no moves along z
  Curv(int na_, D a2_) : na(na_), K((size_t)na_ * na_, 0.0), cA(na_, 0.0), sO(na_, 0.0), a(na_), d(na_), A(na_), a2(a2_) {}
  // eval(r,o,grad,ln|psi|,sign); de=(E_L-E) rs^2; w: weight
  template <class F>
  void add(F&& eval, D w, const D* r, int N3, const V& O, const V& g, D lapln, D lnpsi, int sg, D de, std::mt19937_64& R) {
    std::normal_distribution<D> gs;
    D u = 0;
    for (D x : g) u += x * x;
    D f = std::sqrt(u);
    static thread_local V q, v, o2, g2;
    q.resize(N3);
    v.resize(N3);
    D l2;
    int s2;
    D h = 1e-3 / std::max(f, 1.0);
    for (int e = 0; e < N3; e++) q[e] = r[e] + h * g[e] / f;
    eval(&q[0], o2, g2, l2, s2);
    D u2 = 0;
    for (D x : g2) u2 += x * x;
    D du = (u2 - u) / h * f, rho = std::exp(l2 - lnpsi) * (s2 == sg ? 1 : -1);
    for (int i = 0; i < na; i++) {
      a[i] = (o2[i] - O[i]) / h;
      A[i] = (o2[i] * rho - O[i]) / h;
    }
    D t = 0;
    for (int e = 0; e < N3; e++) {
      v[e] = flat && e % 3 == 2 ? 0 : gs(R);
      t += v[e] * g[e] / f;
    }
    for (int e = 0; e < N3; e++) {
      v[e] -= t * g[e] / f;
      q[e] = r[e] + h * v[e];
    }
    eval(&q[0], o2, g2, l2, s2);
    for (int i = 0; i < na; i++) d[i] = (o2[i] - O[i]) / h;
    D a4 = a2 * a2, c = u * u / (u * u + a4), c1 = 2 * u * a4 / ((u * u + a4) * (u * u + a4)),
      s = w * (c * (lapln + u) + 2 * de * (full ? 1 : c) + c1 * du);
    n += w;
    ss += s;
    cu += w * c * u;
    for (int i = 0; i < na; i++) {
      cA[i] += w * c * f * A[i];
      sO[i] += s * O[i];
      D x1 = .5 * w * (1 - c) * a[i], x2 = .5 * w * c * A[i], x3 = .5 * w * d[i], x4 = .5 * s * O[i];
      D* k = &K[(size_t)i * na];
      const D *pa = &a[0], *pA = &A[0], *pd = &d[0], *po = &O[0];
#pragma omp simd
      for (int j = 0; j <= i; j++) k[j] += x1 * pa[j] + x2 * pA[j] + x3 * pd[j] + x4 * po[j];
    }
  }
  void join(const Curv& b) {
    for (size_t i = 0; i < K.size(); i++) K[i] += b.K[i];
    for (int i = 0; i < na; i++) {
      cA[i] += b.cA[i];
      sO[i] += b.sO[i];
    }
    ss += b.ss;
    cu += b.cu;
    n += b.n;
  }
  V get(const V& Ob, D rs) const {
    V M((size_t)na * na);
    for (int i = 0; i < na; i++)
      for (int j = 0; j <= i; j++) {
        D x = K[(size_t)i * na + j] - .5 * (cA[i] * Ob[j] + cA[j] * Ob[i]) - .5 * (sO[i] * Ob[j] + sO[j] * Ob[i]) + .5 * (ss + cu) * Ob[i] * Ob[j];
        M[(size_t)i * na + j] = M[(size_t)j * na + i] = x / n / rs / rs;
      }
    return M;
  }
};
// eigenvalues and vectors (rows of U) of a symmetric matrix, cyclic Jacobi
// ridge on the parameters: combinations that hardly change psi must not run away
inline void ridge(int n, V& K, const V& S, D mu) {
  for (int i = 0; i < n; i++) K[(size_t)i * n + i] += mu * S[(size_t)i * n + i];
}
inline void jacobi(int n, V& A, V& U) {
  U.assign((size_t)n * n, 0.0);
  for (int i = 0; i < n; i++) U[(size_t)i * n + i] = 1;
  for (int sw = 0; sw < 30; sw++) {
    D off = 0, di = 0;
    for (int i = 0; i < n; i++) {
      di += A[(size_t)i * n + i] * A[(size_t)i * n + i];
      for (int j = 0; j < i; j++) off += A[(size_t)i * n + j] * A[(size_t)i * n + j];
    }
    if (off < 1e-20 * di) break;
    for (int p = 0; p < n; p++)
      for (int q = p + 1; q < n; q++) {
        D x = A[(size_t)p * n + q];
        if (std::fabs(x) < 1e-300) continue;
        D th = (A[(size_t)q * n + q] - A[(size_t)p * n + p]) / 2 / x, t = (th >= 0 ? 1 : -1) / (std::fabs(th) + std::sqrt(th * th + 1)),
          c = 1 / std::sqrt(t * t + 1), s = t * c;
        D *P = &A[(size_t)p * n], *Q = &A[(size_t)q * n], *P2 = &U[(size_t)p * n], *Q2 = &U[(size_t)q * n];
#pragma omp simd
        for (int k = 0; k < n; k++) {
          D u = P[k], v = Q[k];
          P[k] = c * u - s * v;
          Q[k] = s * u + c * v;
        }
        for (int k = 0; k < n; k++) {
          D &u = A[(size_t)k * n + p], &v = A[(size_t)k * n + q];
          D uu = u, vv = v;
          u = c * uu - s * vv;
          v = s * uu + c * vv;
        }
#pragma omp simd
        for (int k = 0; k < n; k++) {
          D u = P2[k], v = Q2[k];
          P2[k] = c * u - s * v;
          Q2[k] = s * u + c * v;
        }
      }
  }
}
// modes of K in the metric S: x = sum_m v_m (v_m.b)/lambda_m, lambda never below the smallest excitation energy
struct Modes {
  int n;
  V T, lam;
  int low = 0;  // T: rows are v_m
  Modes(int n_, const V& K, const V& S, D floor) : n(n_) {
    V d(n), A((size_t)n * n), U;
    for (int i = 0; i < n; i++) d[i] = S[(size_t)i * n + i] > 0 ? 1 / std::sqrt(S[(size_t)i * n + i]) : 0;
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++) A[(size_t)i * n + j] = S[(size_t)i * n + j] * d[i] * d[j] + (i == j ? (d[i] > 0 ? 1e-6 : 1) : 0);
    jacobi(n, A, U);
    V W((size_t)n * n);  // W=S^-1/2 rows
    for (int m = 0; m < n; m++) {
      D z = 1 / std::sqrt(std::max(A[(size_t)m * n + m], 1e-7));
      for (int i = 0; i < n; i++) W[(size_t)m * n + i] = z * U[(size_t)m * n + i] * d[i];
    }
    V KW((size_t)n * n, 0.0), B((size_t)n * n, 0.0);
    for (int m = 0; m < n; m++)
      for (int i = 0; i < n; i++) {
        D x = W[(size_t)m * n + i];
        if (x != 0)
          for (int j = 0; j < n; j++) KW[(size_t)m * n + j] += x * K[(size_t)i * n + j];
      }
    for (int m = 0; m < n; m++)
      for (int l = 0; l < n; l++) {
        D x = 0;
        for (int j = 0; j < n; j++) x += KW[(size_t)m * n + j] * W[(size_t)l * n + j];
        B[(size_t)m * n + l] = x;
      }
    for (int m = 0; m < n; m++)
      for (int l = 0; l < m; l++) {
        D x = .5 * (B[(size_t)m * n + l] + B[(size_t)l * n + m]);
        B[(size_t)m * n + l] = B[(size_t)l * n + m] = x;
      }
    jacobi(n, B, U);
    T.assign((size_t)n * n, 0.0);
    lam.resize(n);
    for (int m = 0; m < n; m++) {
      lam[m] = B[(size_t)m * n + m];
      if (lam[m] < floor) {
        lam[m] = floor;
        low++;
      }
      for (int l = 0; l < n; l++) {
        D x = U[(size_t)m * n + l];
        for (int j = 0; j < n; j++) T[(size_t)m * n + j] += x * W[(size_t)l * n + j];
      }
    }
  }
  // the same from blocks of cov(O,E): modes whose signal is not above its noise are left alone
  V solve(const std::vector<V>& cov, D* gain = nullptr, int* used = nullptr) const {
    int nb = cov.size();
    V x(n, 0.0);
    D G = 0;
    int u = 0;
    for (int m = 0; m < n; m++) {
      V s(nb, 0.0);
      D a = 0, e = 0;
      for (int B = 0; B < nb; B++) {
        for (int j = 0; j < n; j++) s[B] -= T[(size_t)m * n + j] * cov[B][j];
        a += s[B] / nb;
      }
      for (D z : s) e += (z - a) * (z - a);
      e /= nb * (nb - 1.0);
      D f = std::max(0.0, 1 - 2 * e / (a * a));
      if (f > 0) u++;
      a *= f / lam[m];
      G += a * a * lam[m] * (2 / f - 1) * (f > 0);
      if (f > 0)
        for (int j = 0; j < n; j++) x[j] += a * T[(size_t)m * n + j];
    }
    if (gain) *gain = G;
    if (used) *used = u;
    return x;
  }
  V solve(const V& b) const {
    V x(n, 0.0);
    for (int m = 0; m < n; m++) {
      D s = 0;
      for (int j = 0; j < n; j++) s += T[(size_t)m * n + j] * b[j];
      s /= lam[m];
      for (int j = 0; j < n; j++) x[j] += s * T[(size_t)m * n + j];
    }
    return x;
  }
};
// Newton step with a check on independent samples. The measured K has noise, and a step K^-1 b looks for the directions where the noise makes K too small.
// Remedy: mix K with a model of it, K_ij = sqrt(e_i e_j) S_ij, e_i = K_ii/S_ii (every function excites at its own energy). The share a of the model and the
// length of the step are those that give the lowest energy -2 x.b + x.K.x when x comes from one half of the walkers and b, K from the other half.
inline V mixed(int n, const V& K, const V& S, D a) {
  V e(n), M = K;
  for (int i = 0; i < n; i++) {
    D s = S[(size_t)i * n + i];
    e[i] = s > 0 ? std::sqrt(std::max(0.0, K[(size_t)i * n + i]) / s) : 0;
  }
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++) M[(size_t)i * n + j] = (1 - a) * K[(size_t)i * n + j] + a * e[i] * e[j] * S[(size_t)i * n + j];
  return M;
}
struct Checked {
  V x;
  D gain = 0, share = 0, len = 0;
  int low = 0, used = 0;
};
template <class F>
Checked checked(int n, const V* Kh, const V* Sh, const std::vector<V>& cov, D floor, F&& limit) {  // limit(K,S): ridge and step limits, added to K
  int nb = cov.size(), h = nb / 2;
  std::vector<V> c[2] = {{cov.begin(), cov.begin() + h}, {cov.begin() + h, cov.end()}};
  V b[2] = {V(n, 0.0), V(n, 0.0)};
  for (int z = 0; z < 2; z++)
    for (auto& u : c[z])
      for (int i = 0; i < n; i++) b[z][i] -= u[i] / h;
  const D as[7] = {0, .1, .2, .35, .5, .75, 1};
  D sc[7], ln[7];
#pragma omp parallel for schedule(dynamic)
  for (int q = 0; q < 7; q++) {
    D u = 0, d = 0;
    for (int z = 0; z < 2; z++) {
      V K = mixed(n, Kh[z], Sh[z], as[q]);
      limit(K, Sh[z]);
      Modes m(n, K, Sh[z], floor);
      V x = m.solve(c[z]);
      const V& k = Kh[1 - z];
      for (int i = 0; i < n; i++) {
        u += x[i] * b[1 - z][i];
        for (int j = 0; j < n; j++) d += x[i] * x[j] * k[(size_t)i * n + j];
      }
    }
    sc[q] = u > 0 && d > 0 ? u * u / d / 2 : 0;
    ln[q] = u > 0 && d > 0 ? u / d : 0;
  }
  int q = 0;
  for (int i = 1; i < 7; i++)
    if (sc[i] > sc[q]) q = i;
  Checked r;
  r.gain = sc[q];
  r.share = as[q];
  r.len = ln[q];
  V K(Kh[0]), S(Sh[0]);
  for (size_t i = 0; i < K.size(); i++) K[i] = .5 * (Kh[0][i] + Kh[1][i]), S[i] = .5 * (Sh[0][i] + Sh[1][i]);
  K = mixed(n, K, S, r.share);
  limit(K, S);
  Modes m(n, K, S, floor);
  r.low = m.low;
  r.x = m.solve(cov, nullptr, &r.used);
  return r;
}
